# Cell size and band index at the square power

**Theorem 61 (proved).** Let \(0<\delta\le1/2\). In a scalar orthogonally separable medium as in [Theorem 3](NOTES.md), in dimension \(d=2,3\), **any gap**, however narrow, forces every nonzero period to have length at least \(10^{-9}\delta^{-2}\) in mid-gap wavelengths. The volume of any period cell in these units and the band index below the gap are each at least
\[
                            (10^{-9}\delta^{-2})^d .               \tag{P61}
\]
For \(0<\delta\le10^{-4}\) one can use \(5\cdot10^{-7}\) in place of \(10^{-9}\).

**Theorem 62 (proved).** For a scalar 3D sum of an arbitrary bounded periodic planar profile and a bounded periodic profile in the perpendicular coordinate as in [Theorem 22](EVOLUTION.md), every nonzero period of the line factor has length at least \(10^{-9}\delta^{-2}\) and every period cell of the planar factor has area at least \(10^{-10}\delta^{-2}\) in the same units. Every three-dimensional period cell has volume and index at least \(10^{-19}\delta^{-4}\). For \(0<\delta\le10^{-4}\) one may use \(5\cdot10^{-7}\) and \(2.5\cdot10^{-7}\) for the length and area constants, and their product for the volume and index.

In comparison, the lower examples of [Theorems 6](LADDER.md) and [60](BANDLIMIT.md) have width at least \(10^{-7}\delta^2/Y\) with cell side at most \(T=2\cdot10^{13}\lceil10^5\delta^{-2}Y\rceil\) and band index at most \(8 T^d\), where \(Y=\log(2/\delta)\). Thus within the fully separable class the power of contrast for the least cell side and the least band index admitting a gap is also determined, up to logarithms. The volume estimate of Theorem 62 for general planar factors has no such matching construction here.

**Idea.** Over most trial splittings of energy the two summands both have spectral points within \(O(\delta^2)\), by [EVOLUTION U.3](EVOLUTION.md). If a complete gap exists, the two spectral sets in the splitting variable must miss one another. Every such trial point must then be within \(O(\delta^2)\) of a boundary point of **each** set. Counting the boundary points gives a lower bound on the number of bands. All arguments through §4 are **proved**.

## 1. Elementary fibre counts

Use centre 1 in the spatial variables of NOTES. For a factor of dimension \(m\), write \(U\) for its real normalized potential of modulus at most one, \(\Gamma\) for a period lattice, \(V_m\) for its cell volume divided by \((2\pi)^m\), and \(\omega_m\) for the volume of the Euclidean unit ball. We use the additive fibre matrices on the full labels \(p\in k+\Gamma^*\),
\[
                     H(k)=\operatorname{diag}(|p|^2)-\delta U ,
\]
where multiplication has entries \(\widehat U(p-p')\). They are self-adjoint on the free diagonal domain by bounded perturbation. For clarity, only the following elementary facts about them will be needed. Let \(S\) be the union over all real \(k\) of the spectra of \(H(k)\). This is closed in \([0,1]\), in the relative topology there, and all its points there are eigenvalues of some fibre. Moreover when \(\delta\le10^{-4}\), the number of components of
\[
                    [1/4,3/4]\setminus S
\]
is at most \(2V_1\) for \(m=1\) and \(4V_2\) for \(m=2\).

Here is a direct verification as in [PERIOD K.1](PERIOD.md). At energies in \([0,1]\), eliminate the exterior of a finite label set containing every \(|p|\le2\). Its exterior block \(C(E)\) in \(H(k)-E\) is positive with bounded inverse into the free domain by the diagonal inverse and the geometric series. The remaining finite matrix \(A(E)-B C(E)^{-1} B^*\), where \(A\) is the inner block and \(B\) the coupling, has a zero mode precisely at spectral points, since otherwise block elimination solves every equation with bounded inverse. A zero mode lifts by the same elimination. Locally in \(k\) one may use fixed reciprocal indices for the inner set, keeping all exterior lengths greater than 2. The finite matrix is continuous in \(k,E\) by continuity in norm of the exterior diagonal inverse and its series. The label sets at reciprocal translates are unitarily identical, so compactness of a closed reciprocal parallelepiped proves the asserted closedness.

The strictly negative count of the finite matrix equals the maximal dimension of a space of strictly negative form for \(H(k)-E\), by completing the positive exterior square. This holds on the free operator domain and on the form domain, using the same exterior solution. Thus the count is independent of the finite set. It is nondecreasing in \(E\) and strictly increases across a fibre eigenvalue, also clear from the derivative \(-I-B C(E)^{-2}B^*\le-I\). At \(E\notin S\) the count is constant in \(k\) by continuity and connectedness. It is constant on a complementary component, and strictly larger on any later component, by choosing a fibre with an intervening eigenvalue. It is bounded below and above, respectively, by the numbers of labels satisfying \(|p|^2<E-\delta\) and \(|p|^2\le E+\delta\), by testing subspaces and using the perturbation norm. Average over a reciprocal cell of volume \(1/V_m\), unfolding to the corresponding balls. This bounds the common integer between
\[
           \omega_m V_m (E-\delta)_+^{m/2}
                       \quad\text{and}\quad
           \omega_m V_m (E+\delta)^{m/2}.                          \tag{P63}
\]
For \(E\in[1/4,3/4]\) and the stated small contrasts it is at least 1. Counting distinct integers gives the component bounds. This argument only requires finiteness of the count, with no lower estimate on the width of any complementary interval.

For the full scalar problem apply the same analysis at \(E=1\). The fibre weight \(\rho=1+\delta V\) is positive and invertible, and conjugation of \(-\Delta-\rho\) by \(\rho^{-1/2}\) preserves the negative dimension. Thus the integer is the number of weighted bands below the gap. More explicitly, in the weighted representation the spectral projection below 1 has rank equal to the maximal strictly negative dimension for the shifted operator, by the spectral theorem. Since the dimension is finite this part consists of eigenvalues. All fibres avoid 1 by the cutoff test of NOTES §2. Thus with \(V_d\) the normalized volume of the full cell the band index \(b\) satisfies
\[
                             V_d\le b\le8 V_d                     \tag{P64}
\]
by (P63) at \(E=1\), since \(m=d=2,3\). For the full problem also any nonzero lattice period has length \(>1/4\) wavelength. Indeed if its vector \(z\) has length \(\le\pi/2\) in centre-1 coordinates, choose \(k\cdot z=\pi\). Every label has length at least 2, forcing the count to be zero, in contradiction to (P64).

For completeness, on \((0,1)\) the fibre union above agrees with the additive full-space spectrum. One inclusion follows by cutting off a quasi-periodic eigenfunction after truncation in the free graph norm. For the other, any energy in this interval outside \(S\) has positive distance from it. Fourier transform and group the Fourier variable as \(k+q\), with \(k\) in a reciprocal parallelepiped and \(q\) in the reciprocal lattice. This is an isometry to square-integrable functions of \(k\) with values in the label space, by partition of the integral. The additive operator acts by the displayed matrices there, first for polynomial \(U\) by Fourier translation, then for bounded measurable \(U\) by bounded trigonometric convolution averages as in LAMELLA §1. The latter multipliers converge strongly on the full space by cell \(L^2\) convergence and uniform boundedness. On each fibre they also converge strongly, first on finite label vectors by Parseval, then by density. Dominated convergence gives the assertion. The fibre spectral distance bound integrates to a positive lower bound on the norm of the full residual, excluding this energy by self-adjointness.

## 2. Finding boundary points

Write \(V=U+W\) with separated variables on orthogonal subspaces of dimensions \(1\) and \(d-1\). By shifting constants we may assume both have modulus at most one. Indeed subtract the midpoint of the essential range from the first and add it to the second, then use independence of the subspaces. Let \(S_1,S_2\) denote the respective additive fibre spectral unions from §1. If \(E\in S_1\) and \(1-E\in S_2\) in \(I=[1/4,3/4]\), the product of the two fibre eigenfunctions gives a nonzero quasi-periodic solution of the scalar equation at 1, impossible by (4) of NOTES. One can first truncate each Fourier series in the free graph norm, take products, and cut off as in NOTES §2. This proof uses only the product periods, whether or not the lattice being measured is given in product form.

For \(\delta\le10^{-4}\) let \(h=100002\delta^2\). By (U6) of EVOLUTION, each \(S_i\) satisfies
\[
              |\{E\in I:\operatorname{dist}(E,S_i)>h\}|\le .03 .   \tag{P65}
\]
To be precise about the use of the fibre sets, apply that proof with \(t=10^5\delta^2\). The only use of the full-space distance in U.3 was to show that the matrix with \(|p|\le2\) at the displaced momentum has no eigenvalue within \(t\) of \(E\). The same exterior correction there has residual at most \(t+\delta^2\) in the full fibre at that displaced momentum, and vector norm at least 1. Thus distance greater than \(h\) to the union of fibre spectra suffices by the fibre spectral theorem. All remaining steps of U.3 are for those finite matrices alone. This yields (P65) without requiring a full-space decomposition theorem.

Use \(J=[.251,.749]\). The set of \(E\in J\) within \(h\) of both \(S_1\) and \(1-S_2\) has length at least \(.498-.06>.43\). For each such \(E\) the closed interval \([E-h,E+h]\) lies inside \(I\) and contains points of both disjoint closed sets relative to \(I\). Hence it contains an endpoint of a complementary component of each set, by following the segment between those points. Each component has at most two endpoints, and each covers at most \(2h\) in the trial variable. Therefore the number of complementary components of **each** is at least
\[
                        \frac{.43}{4h}>10^{-6}\delta^{-2}.          \tag{P66}
\]
Applying §1 proves the length and area bounds at small contrast. For a fully separable profile use this with each coordinate in turn singled out as the line.

## 3. Lattices of the full profile

If \(z=(z_1,z_2)\) is any period of \(U+W\), the changes of the two separate functions under their respective translations add to zero a.e. Each is thus a constant by Fubini, and iteration and boundedness force both constants to vanish. Conversely a pair of periods is a period. There can be no continuous freedom of translation in the full problem. More explicitly there is no nonzero period vector of length \(\le\pi/2\) even if we begin with only some given lattice of periods. The full period group is closed by continuity of translation in cell \(L^2\). If there were nonzero periods tending to zero, choose a convergent subsequence of the unit directions. Taking integer multiples to approximate any fixed length along that limit direction shows all its real multiples are periods. Equivalently by translating Fourier coefficients, if the Fourier support fails to span the space then a whole line is a group of periods. Such invariance would preclude a gap, as we now detail.

When the support spans the full space, choose \(d\) independent occupied frequencies. Every period pairs with each to an integer multiple of \(2\pi\), so the full period group is contained in a lattice and contains the given lattice. It is a full lattice itself. For example in integer coordinates any full-rank subgroup of \(\mathbb Z^d\) has a basis by choosing a least positive first coordinate and inducting on the subgroup with that coordinate zero. Thus the argument after (P64) applies to every period. If the support spans a proper subspace, the profile depends only on the projection onto that subspace and is periodic there, by the discrete subgroup argument in [LAMELLA §2](LAMELLA.md). Take any additional nonzero period of length \(\le\pi/2\) along a missing direction and a product lattice including it. This contradicts the same argument. This also covers a constant profile. The same reasoning for the projection subspaces shows that the separate period groups in the splitting are full lattices, since each is discrete and contains a full period lattice of its factor.

It follows that for every contrast the line lengths are \(>1/4\) in wavelengths and the planar period area is at least \(\pi/64\), by placing a disk of radius \(1/8\) in the plane torus, with no overlapping translates. These crude bounds imply the stated constants for \(\delta>10^{-4}\). The smallest cell volume for the full profile is the product of the smallest factor volumes, since the full period lattice is the orthogonal product of the factor groups. Every other period lattice is a sublattice with at least that volume by the determinant of its integer change of basis. For fully separated axes every period has coordinate components that are periods on those axes, so every nonzero vector has at least the stated length. Equation (P64) proves the band index assertions, including the upper estimate for the lower examples.

## 4. Uniform errors

If \(V_0=U+W\) is used as an approximation to an admissible scalar \(V\), then whenever \(w(V)>4\delta\|V-V_0\|_\infty\) the same component argument applies to the **comparison profile** in the actual mid-gap units. Indeed a product solution for \(V_0\) would violate (4) by adding this error. For small contrast (P65)–(P66) are unchanged. The factor lattice length and area estimates for small contrast therefore apply to \(V_0\). This conclusion concerns the periods of the two comparison functions. No relation between their periods and those of the perturbed profile is needed.

## 5. Checks

**Numerical.** [product_period.py](scripts/product_period.py) tested the Schur derivative and negative counts in finite fibres in dimensions 1–3. The largest derivative error was below \(3\cdot10^{-11}\). Averaging free counts on skew grids gave absolute discrepancies below .002 for the sampled radii. A test with up to 509 interlaced intervals checked coverage of points close to both sets by the endpoint neighborhoods separately on each side. The script checks the numerical constants as well. The input estimate (U6) is tested in evolution.py and evolution_energy.py. These tests do not certify intervals free of spectrum.

## 6. A width and cell result for binary media

**Theorem 63 (proved).** In scalar 3D at \(0<\delta\le1/2\), fix any orthogonal axes and \(R\ge4\) in the mid-gap variables. Put
\[
     E_R=\sum_{\substack{|q|\le R\\ q\ \mathrm{off\ all\ three\ axes}}}
                                      |v_q|.
\]
For a gap satisfying
\[
                    w>2000\delta^2/R^2+4\delta E_R,                \tag{P67}
\]
every nonzero period has length at least \(10^{-11}\delta^{-2}\) mid-gap wavelengths and the band index is at least \((10^{-11}\delta^{-2})^3\).

In particular consider binary \(V=\pm1\) with \(E_R=0\) at \(R=10^7\sqrt Y,\ Y=\log(2/\delta)\). The width supremum for such gaps lies between \(10^{-10}\delta^2/Y\) and \((3\cdot10^6+80)\delta^2\). Every gap at least as wide as the lower bound satisfies the necessary length and index bounds above. Such gaps are realized with a cubic cell of side at most
\[
                T'=2\cdot10^{13}\left\lceil6.4\cdot10^6
                                     \delta^{-2}\log(16/\delta)\right\rceil
\]
mid-gap wavelengths and band index at most \(8(T')^3\). This determines up to logarithms the exponents of width and of required cell size for these near-square binary examples. The Fourier restriction is made at the actual gap being considered. The conclusion does not apply to all binary media.

**Proof.** For \(\delta\le10^{-5}\) take \(U\) equal to the sum of the three projections of \(V\) onto the axis frequencies, subtracting twice the mean. As in [LAMELLA §2](LAMELLA.md) it is a sum on orthogonal coordinates, has norm at most 5, and has all the periods of \(V\). Use (L54) at \(\lambda=1\) with cutoff \(R/2\) and \(\alpha=1/((R/2)^2-1)\le6/R^2\). With \(d_U,d_V\) the additive distances there,
\[
       w\le4d_V\le 8d_U+4\alpha(1+2\cdot5^2)\delta^2+4\delta E_R .
\]
Indeed the compressed difference costs at most \(\delta E_R\), and \(\alpha(d_U+5\delta)\le10\alpha\delta<1/2\). Thus (P67) implies \(d_U>0\). The proof of §§1–3 applies to \(U/5\) at contrast \(5\delta\) in the same variables. The only use of spectral exclusion in §2 is that energy 1 cannot be the sum of factor energies, and the strictly positive additive distance gives precisely that exclusion by cutoff. In particular we do **not** change coordinates to the centre of the comparison gap. Every nonzero period of \(U\), including each period of \(V\), has length at least \(5\cdot10^{-7}(5\delta)^{-2}\). Every cell for \(V\) also has at least the corresponding product volume by §3. Apply (P64) to \(V\). For \(\delta>10^{-5}\) the bound \(1/4\) on period length and the positive integer band index suffice for the stated constants.

For the binary class, (P67) follows from \(w\ge10^{-10}\delta^2/Y\) since \(2000/R^2=2\cdot10^{-11}/Y\). The upper bound follows from (L52) at \(\eta=1\). For the lower examples repeat the proof of [Theorem 53](LAMELLA.md) with \(B=10^7\sqrt Y\) in place of \(10^5\sqrt Y\). No change to \(T'\) is needed. The bound for the exterior error decreases. Both the projection and exact binary realization preserve the prescribed coefficients through length \(2B\) in the variables of the construction. There the target is supported on three axes, and \(R\sqrt{\lambda_{\rm mid}}\le\sqrt3 B<2B\). Thus \(E_R=0\) in mid-gap units. The larger value of \(B\) gives a slab thickness between \(10^{-11}/\sqrt Y\) and \(2\cdot10^{-10}/\sqrt Y\) in mid-gap wavelengths, using \(N=1000\lceil BT'/\pi\rceil\) and thickness \(T'\sqrt{\lambda_{\rm mid}}/(2\pi N)\). The variation in the positive fraction and slope bounds are unchanged. Equation (P64) gives the asserted index.

**Numerical.** The last part of product_period.py checks the cutoff, width, slab size and transfer constants. A first choice of the stated thickness range for this variant was off by a factor of 100 and failed the direct test. The range above uses the corrected conversion. See lamella.py and shell_comparison.py for the matrix tests in the underlying construction.

# A localization construction with nonperiodic comparison material

**Theorem N (proved).** In [Theorem J](pairs.md) one can remove periodicity even from the *undeformed* comparison dielectric used to design the higher-order probabilities. I give a precise sense below, including an obstruction to approximating the comparison dielectric by any weakly strained periodic scalar. The proof first constructs a common complete gap for an uncountable family of scalar three-dimensional media. In the actual process the spectrum fills the window and the states there localize.

## 1. What changes in J

Fix any integer $m\ge3$ and any $\delta>0$. Use all definitions and parameters in J, including (J1), (Q1), (Q9) and the window choices in Section 2 of [Q](power-packing.md), with the following change in step 1 of Q. Use the same allowance $z$ there. For $\rho=z/1024$, with successive halvings as needed, use
$$
    d_0=2^{-24}\rho^{103},\qquad F=16\rho^{-97},\qquad
     U=\rho^{-200}.
$$
Use the algorithm in Sections 2–4 below to choose $f_c$ in the same range as (C2) and **eight** scalar arrays on the centered reference unit cube. All have the same voxel grid with $M_c\le\rho^{-1298}$ subdivisions per axis. Their values are multiples of $\rho^{241}$, and they satisfy
$$
 \begin{split}
 1\le\sigma_{abc}&\le 1+20\rho\le 1+z/4,\qquad a,b,c\in\{0,1\},\\
 \sigma_{ab1}(u)-\sigma_{a'b'0}(u)&\ge \rho/8
          \qquad\text{at every voxel $u$, for all $a,b,a',b'$}.     \tag{N1}
 \end{split}
$$
All eight arrays are distinct. Generate three doubly infinite sequences of mutually independent fair bits $(X_i),(Y_j),(Z_k)$, independent of all other data. In the reference cell with center $(i,j,k)$, use
$$
                  \sigma(u+(i,j,k))=\sigma_{X_i,Y_j,Z_k}(u).
$$
Use half-open voxel and cell conventions. The step-2 bias lookup of Q is now used at the values of all eight arrays. This defines the random reference bias field $\mathfrak s$. As in J the bias at a physical anchor $a_h$ is $\mathfrak s(\Phi_0(a_h))$. Here $\Phi_0$ is (28) with initial scale $R_0=U^{400}$. Neither map nor arrays are used to place the potential parents. In particular the actual permeability is one and the dielectric takes only the values one and $1+D$, differing by at most $\delta$.

All localization, occupancy, geometric and low-order statistical conclusions of J hold, with the template side now the **unit of the array construction**. In particular the physical process is stationary mixing, has no periodic subset of centers, and for small $\delta$ the occupied interval has width $\Theta_m(\delta^{6m})$ in squared frequency, with an upper bound $O_m(\delta^{-200m})$ vacuum wavelengths on the asymptotic amplitude length. [Theorem Y](packet.md) holds with this process as $\mathbb P_1$, with unchanged $\mathbb P_0$. The powers concern the limit of small allowance for fixed $m$.

Define the comparison by the homogeneous static responses of the **finite stage** in [Q, Part I](power-static.md),
$$
               e_{\rm cmp}(x)=c_{\mathfrak s(\Phi_0(x))}.
$$
This is an auxiliary local coefficient on which the two energy tests in Q are based. It is neither a homogenization limit taken in the spectral conclusion nor the binary physical material. Almost surely, for **all** bounded measurable periodic scalars $G$ (any full-rank lattice) and all $C^1$ diffeomorphisms $\Xi$ with singular values in $1\pm10^{-6}$,
$$
                   \|e_{\rm cmp}-G\circ\Xi\|_\infty\ge \rho/40.       \tag{N2}
$$
The norm is essential supremum on all of space. For sufficiently small $\delta$ the corresponding obstruction for $\mathfrak s\circ\Phi_0$ itself is bounded below by a positive constant depending only on $m$. Thus a periodic approximation at the $U^{-12}$ accuracy used for the local comparisons is ruled out even allowing this class of distortions.

There is still long-range design in this theorem. The construction uses a reference grid and correlated axis choices, with common families of reflecting layers. It gives no localization theorem for removing all those correlations. [Small-case numerical tests](../code/words.py) of the argument and [output](../data/words.log) include a discrete transfer test illustrating the uniformity in the number of cuts.

## 2. Vertical cuts, allowing arbitrary words

We prove a common exclusion $[f_c-5d_0,f_c+5d_0]$ for every choice of the three sequences. The same holds on every integer-side cubic torus, with any twist, using arbitrary cyclic words in the three directions. First we give the existence argument needed for small $\rho$, with more clearance. Use [Part I](power-layers.md), [Part II](power-channels.md) and [Part III](power.md) of the power theorem. In Sections 2–3 here $h$ denotes the temporary vertical step of (B1), unrelated to the physical parent pitch (Q9). All constants are independent of the length of the cyclic words.

Use the **entire** vertical barrier list of Part II, Section 3, as one word $B$ of length $Z_b$. Use two additional constant words $D_-,D_+$, each of length $Z_b$, with respective values
$$
               2-1.65\rho+\theta,\qquad 2+1.65\rho+\theta .
$$
Here $0\le\theta\le\rho/4$ is the common shift of Part II. The two allowed types of vertical block are
$$
                      B D_-,\qquad D_+ B .
$$
Each has length $Z=2Z_b$, a multiple of $h$, and $|t-2|\le2\rho$. At every height in the block the value in the second type exceeds that in the first by at least $.65\rho$, since all the values in $B$ lie in $2+\theta+[-\rho,\rho]$. Keep (B1) and (B2) with this $Z$, and choose $L$ as in Part II, Section 4. In vertical tile $k$ of length $L$ use $L/Z$ consecutive blocks of type $Z_k$. The following argument in fact allows arbitrary choices at every block.

There are just four short untwisted comparison words,
$$
                     B,\quad B D_-,\quad B D_+,\quad B D_- D_+ .     \tag{N3}
$$
Apply the shift choice at $p=0$ from Part II, Section 3, simultaneously to these four words in both polarizations. Each length is between $Z/2$ and $3Z/2$ and every plateau shifts by exactly $\theta$. The excluded measure is still $O((1+\rho Z)a)$ with $a=c_5/Z$, so we can decrease the fixed $c_5$ and make it less than $\rho/4$. Let $\mathcal T$ now be the union of the untwisted roots in $[-a,4]$ for these four words in both channels. By (B8) and the counts there, it has size $O(Z)$ and lies in $(a,3)$.

For a twisted root $-a/2\le p\le3$ on a cyclic sequence of blocks use the **same** useful barrier from (B9)–(B11) in every $B$. The choice only depends on the channel, $p$ and the common parameters. Normalize the state $(x,y)$ in (B5) by $\|x\|_2=1$. As in Part II, Section 2, its full $H^1$ norm is bounded by a constant, using the scalar energy identity and the equations. Sum the squared magnitudes of the two-entry state at the starts and ends of the selected barriers. This sum is $\le C$, since the trace bound on a unit interval costs at most twice the integral there of the squared field and squared derivative. Take these intervals *inside* the barriers, which have length greater than two. The squared magnitudes at all selected midpoints therefore sum to $\le C h^{60}$ by (B9).

Cut at these midpoints, extending by the twist through the original seam. On each resulting arc subtract linear ramps taking both entries to zero at the two ends and vanishing a unit distance inside. The sum over arcs of the squared $H^1$ norms of the corrections is $\le C h^{60}$, hence so is the sum of squared residual norms for (B5). The sum of squared corrected scalar norms is at least $1/4$. On some arc the residual is thus at most $C' h^{30}$ **times** its nonzero scalar norm. Both corrected entries are periodic on that arc. The material on the arc up to cyclic rotation is a word of (N3). Indeed it contains the last part of $B$, possibly $D_-$, possibly $D_+$, and the complementary first part of $B$. There is no factor in this estimate growing with the total number of arcs, even if most of the original mass lies on a few of them.

Apply the scalar inverse and root estimate following (B8) to the normalized corrected trial, also for $p$ slightly negative. The proof there applies verbatim on $[-a/2,3]$, since comparing levels within $16\mu$ for sufficiently small $\mu$ still stays inside $[-1,4]$. This yields a member of $\mathcal T$ within $C h^{30}$ of the original $p$. The lower spectral-distance argument giving (B12) works on the entire sequence since all constants for the coercive and shifted form bounds there are independent of the interval length. This proves (B12) for all vertical words.


## 3. Horizontal choices and the eight scalar arrays

Use the common horizontal list of Part II, Section 4, with cutoffs, for the new $\mathcal T$. It fits in the first half of $L$ with space to spare on each side by the same length estimate. The two horizontal types use that identical first half. Put $+1$ or $-1$ in the second half, except for smooth cutoffs to zero close to both ends. These can be zero within distance one of each end and have a transition over the next unit interval. Use the resulting profiles according to $X_i$ and $Y_j$ in the respective directions, writing them as $V_x,V_y$. They and all their fixed-order derivatives remain uniformly bounded, and each type is smooth across its seams. Use $V_x(x)+V_y(y)$ in (B3).

For $T\in\mathcal T$, any twisted horizontal eigenvalue of (B13) on such a cyclic sequence, up to energy $2T$, is within $C h^{30}$ of one of the two **single-type** untwisted spectra on length $L$. Indeed the same barrier in each first half works, by (B14) and the flat piece estimate. For the normalized eigenfunction and its derivative the combined $H^1$ norm is bounded by the energy identity and the differential equation. Repeat the preceding cut argument using cubic ramps as in Part II, Section 4, subtracting field and derivative at each cut to achieve zero for both. The sum of squared $H^2$ costs is $\le C h^{60}$ since the cubic satisfying four endpoint conditions on length one depends linearly and boundedly on the data. Between successive cuts lies one second half and the complementary parts of identical first halves. These give exactly the claimed two possibilities after rotation. The trial with small relative residual proves the assertion by the scalar spectral theorem.

Now use the shell count of Part II, Section 5, for all four pairs of single-type spectra. The excluded length bound is still $C Z g L^2=o(1)$. Choose one good offset. With (B12) this proves (B7) for the horizontal channels of **every** cyclic pattern, with every twist and the same inverse bound. Orthogonality and separation at fixed $T$ use only the additive form of the horizontal weight inverse in (B3), namely a constant plus a sum of two one-variable functions.

To implement this with only eight types of physical tile, the following locality points matter.

1. The fixed durations in Part I, Sections 2–3, are common to all $t$ and horizontal profiles. The symmetrizations using transformed copies use only the unvaried probes. All baseline functions have periods dividing $L$ in the horizontal coordinates. The subsequent corrections from Sections 4–6 can be implemented by **local** expressions in $t$ and the horizontal function $v=(w-1)/b$. Indeed the compensated frequency shifts in the interpolation there use only multiplication, differentiation and the fixed grid exponentials. The slot inverse is a fixed finite matrix. Choose fixed decompositions for each of the bracket formulas and implement each subsequent discrepancy by the same linear rules, without omitting terms when a profile happens to vanish. This uses no translation or rotation of the variable input profile. The integrations in the formal calculation are over slot times. Consequently one can use the same recipes for every side and every word. Choose all starts at horizontal coordinates differing by multiples of $L$. Each physical step on a given tile is determined by its three bits, the horizontal coordinates within it and its height index.
2. On a cube of side $nL$ with cyclic words of length $n$ the proof of Part III, Section 2, gives (C3) **directly**, with vertical sampling and integration over $nL$ and horizontal norms over the whole plane torus. All estimates (C4)–(C6) are integral or squared-sum estimates with uniform constants. Horizontal smoothness persists across seams. The only inverse bound needed after interpolation is (B7) on this whole box. No splitting into vertical translates by $Z$ is used.
3. In (C7) choose the fixed $\gamma$ so small, then $\rho$ so small, that $|\alpha_j-1|\le.005$ for all nine coefficients. This follows from the same contraction on the ball of that radius. Use $l=L/\lceil L/h^{24}\rceil$ in Part III, Section 4, on each tile, and the same $\lambda$ as there. Sublayer interfaces occur at identical locations in all tiles, so the list of good cubes is the same. In bad cubes fill with $t$ at the vertical cube center (using a right-hand convention at an interface), instead of two. Only boundedness and ellipticity there were used in (C8). The rest of the comparison is unchanged on the $nL$ box.
4. At corresponding points of good cubes the nine microscopic cosine phases are identical. The difference in scalar values due to the amplitudes alone is at most $9\rho(\sqrt{1.005}-\sqrt{.995})<.1\rho$. The shift $3\rho^2/(2t)$ costs $O(\rho^2)$ at worst. Thus before normalization the vertical labels give a pointwise separation at least $.5\rho$ for small $\rho$, also on the bad cubes and regardless of the horizontal labels. Divide by $2-13\rho$ as in Part III. Round down on the common grid as there. To ensure distinctness, one may add between zero and seven grid units of size $\rho^{241}$ to the value at the first voxel of each array, choosing the smallest addition giving a first value distinct from earlier ones in lexicographic order. There is slack since $(2+13\rho)/(2-13\rho)\le 1+15\rho$ for small $\rho$. This gives (N1) and all grid conditions.

The relative form cost in step 4 is still $O(h^{12})$. The scaling and rounding estimates in Part III, Section 5, therefore give some permitted $f_c$ with exclusion of the interval of radius $10d_0$ on **every** cyclic cube, at every twist.

## 4. A halting test for infinitely many configurations

At each candidate $\rho$ enumerate the finite list of eight-tuples and centers in Part III, Section 6 with (N1), including distinctness and using a common $M_c$. The following test replaces the phase net. Take an odd integer $n$, the least one at least $1000/d_0$. Test only the $2^{3n}$ choices of axis words on the **untwisted** $n$ cube in the final units. Seek exclusion of the closed interval of radius $6d_0$ on all these tori. Concurrently seek a spectral witness in the open interval of radius $9d_0$ on any one of them. Use [(26)](packing.md), with the actual torus side in the momenta, and the ordering conventions of Part III. Each candidate test halts by strict separation or the existence of a witness, by fixed-side convergence for finitely many tori. Accept the first successful exclusion, halving $\rho$ if the whole list failed. By Section 3 the first $\rho$ suffices for $z$ sufficiently small and this always terminates.

To prove sufficiency, use the first-order operator (1). For a large box cutoff take $\chi(x)$ equal to the product of three cosines $\cos(2\pi x_j/n)$ on $|x|_\infty\le n/4$, extended by zero. Write $\chi_y(x)=\chi(x-y)$. Then
$$
 \|\nabla\chi\|_2/\|\chi\|_2=2\pi\sqrt3/n,\qquad
 \|[T,\chi_y]\Psi\|_W^2\le (2\pi)^{-2}
                    \int|\nabla\chi_y|^2|\Psi|_W^2 .
$$
This is the curl product rule with $W\ge I$. Any such cutoff of a field for arbitrary axis words lives, by zero extension and an integer translation, on one of the tested tori, with identical coefficient on its support. Only $n/2+2$ consecutive cells per direction can be touched and the unused cells may be filled arbitrarily. At any $|f-f_c|\le5d_0$ we have the residual lower bound $d_0\|\chi_y\Psi\|_W$ on each such cutoff. Integrate in squared norm over all $y$ and use the triangle inequality and Fubini. Dividing by $\|\chi\|_2$ gives
$$
             d_0\|\Psi\|_W\le\|(T-f)\Psi\|_W+(\sqrt3/n)\|\Psi\|_W .
$$
This applies on all space, and excludes the interval by self-adjointness. For arbitrary cyclic tori lift the twisted field to the cover and average $y$ over one period cube instead. The same identities hold with the field norms over that cube, since the squared densities are periodic. This proves the full exclusion, including for words much shorter or longer than $n$.


## 5. From comparison to packing

Condition on $\Phi_0$ and the three label sequences. Reference boxes are unions of whole unit tiles and their identifications are exactly covered by cyclic words. Thus the comparison $\sigma_0=c_-\sigma$ in Q has the claimed clearance on $J_{6d}$ there. The proof of (Q6)–(Q8) for that torus only uses the grid of the voxel faces, the possible range of the coefficient, and comparisons on individual cubes. The spectral exclusion then uses that clearance. In (Q9)–(Q12) recentering simply reindexes the words by the reference center, and the bias lookup has the same error $<\eta$ with $\eta=U^{-12}$. The local homogeneous coupling applies whenever the anchor stays in the prescribed voxel. This proves the starting estimate (6) with the same conditional bound.

The finite-volume response and interval concentration in J, Sections 3–6, use no information on those labels. Conditional on this environment the local determination, separated-box estimate (P8) and scale induction are unchanged. In particular stationarity conditional on this environment is not required. Only uniform bounds over centers are used. Every finite visibility assignment still has the probability lower bound used for occupation and for the obstruction to a bounded-displacement matching. All joint probabilities on fewer than $m$ members of a group agree with the zero-bias law. This proves the corresponding claims in Section 1 by J. For Y the sole further change to its proof is to include all three sequences in the conditioning of (Y7). Its list argument is uniform, and the unmodulated model and its estimate (Y1) are identical.

We give the stationarity and mixing details separately, since without the phase fluctuations one axis label could be shared by two very distant windows. Use the construction of [(28)](packing.md), with its independent uniform additive phase $\Theta$. Under translation, the lifted map changes in law by an integer shift of its values after reduction of the phase at the new origin. Its increments have stationary law. The new phase is uniform independent of the increments, by conditioning on the fields of all layers. Reindexing the three label sequences by the respective components of the shift leaves their independent law unchanged even conditionally on all phase data. This proves stationarity.

For any fixed two windows, translated apart by $x$, every coordinate of the displacement $\Phi_0(x)-\Phi_0(0)$ escapes each bounded interval in probability as $|x|\to\infty$. Indeed use layers with $6R_j<|x|$. With the fixed positive probability in the proof of (28), the value at $x$ contains an independent uniform vector arising from an isolated center, on an event determined by locations alone. Its mark does not affect the origin. These events are independent across layers. Their count tends to infinity in probability by the variance bound for the sum of Bernoulli variables. Condition on the locations and all data except these marks. For $r\ge2$ successes, each coordinate of the increment has conditional density bounded by
$$
             \int_{\mathbb R}|\sin(\pi t)/(\pi t)|^r\,dt
                 \le C/\sqrt r.
$$
Use convolution and Fourier inversion. On $[-1,1]$ bound the absolute sinc by $\exp(-c t^2)$ using its quadratic expansion and strict inequality off zero, and integrate $(\pi|t|)^{-r}$ outside. This proves the escape even along an axis orthogonal to the coordinate in question.

By the uniform Lipschitz bound, with probability tending to one the two windows thus use disjoint lists of labels on **each** axis. Given the lifted map their label averages factor on this event. Each single-window average depends only on phase modulo one at its center and local increments, since any integer shift just reindexes the relevant labels. These data are mixing by the proof in [P, Section 5](packing-poisson.md). To include real lifted increments in that argument, truncate their series with the same deterministic local tail bound, retaining phase modulo one at the center. A nonzero opposite pair of phase harmonics is damped using the omitted independent separating layers, exactly as there. The zero harmonics factor for the truncated increments. Approximation by bounded continuous functions of finite evaluations then gives the assertion for the window data, using the continuity of the lifted map. Thus the two label averages also factor asymptotically after averaging over that map. This proves mixing of the bias field. Taking the product with the independent Poisson inputs and applying the translation-covariant packing rule proves the physical mixing claim.

## 6. Obstruction to a periodic approximation

At each voxel the difference between the responses $c_s$ for label one and label zero in the third coordinate is at least $c_-\rho/8-2\eta\ge \rho/9$ by (N1) and the lookup accuracy. For example, conditional on the map and both other sequences the variance at a fixed point is at least $(\rho/18)^2$. Almost surely for arbitrarily large integers $q$ there are reference cubes of side $q$ made entirely of type $000$ and others entirely of type $001$. Indeed each of the three sequences almost surely contains all constant runs of each fixed length, by independent trials on disjoint intervals and countable intersection. Use the runs independently for each coordinate. The reference averages of $c_{\mathfrak s}$ on these cubes differ by at least $\rho/9$.

Fix such a realization and suppose (N2) fails. Composing with $\Phi_0^{-1}$ in reference coordinates, we have an approximation of $c_{\mathfrak s}$ by $G\circ A$ where $A=\Xi\circ\Phi_0^{-1}$. The essential oscillation of $G$ is at most $42\rho$ since the range of $c_{\mathfrak s}$ lies in $[c_--\eta,c_-(1+20\rho)+\eta]$, $c_-\le2$, and these maps preserve null sets in both directions. The ratio of the upper and lower bounds on $|\det DA|$ is at most
$$
    \left(\frac{(1+10^{-6})(1+\epsilon)}
                 {(1-10^{-6})(1-\epsilon)}\right)^3<1+10^{-5},
              \qquad \epsilon=12U^{-400}.
$$
Therefore the average of $G\circ A$ on a cube differs from the ordinary average of $G$ on its image by at most $42\cdot10^{-5}\rho$, by subtraction of the essential lower bound and change of variables. The latter averages approach the common period mean uniformly over positions as the side $q$ tends to infinity. Indeed a fundamental parallelepiped tiling leaves at most a boundary strip of fixed thickness depending on the lattice. Its volume inside the image is $O_G(q^2)$ because $A$ and its inverse are globally Lipschitz with constants less than two by the derivative bounds. The image volume is bounded below by $q^3/8$. The difference between the two reference averages is thus bounded above in the limit by $(2/40+84\cdot10^{-5})\rho<\rho/9$, a contradiction. This argument is deterministic on the single run event and holds simultaneously for the full class of maps and scalars.

For the bias assertion, suppose $\|\mathfrak s\circ\Phi_0-\widetilde s\circ\Xi\|_\infty\le r$ with periodic $\widetilde s$, clipped to $[-1,1]$ if needed. As a function of the constant bias in the stopped model, the expansion (P4) has coefficients independent of the bias through order $m-1$. The coefficient at order $m$ is affine in the bias with slope of magnitude at most one. Indeed in any $m$ visits the only bias dependence can come from a single fully visited group, and its conditional law is affine. Apply this argument first to the regularized translation integrals of (P5), then pass to the limit. Each endpoint coefficient is bounded by one by the contraction estimate. All higher coefficients are bounded in the same way. Taking $G=c_{\widetilde s}$, measurable by continuity, therefore gives
$$
      \rho/40\ \le\ r D^m+2D^{m+1}/(1-D).
$$
Since $\rho=\Theta_m(D^m)$ for small allowance this proves the last assertion of Section 1.

**Scope.** The exclusion (N2) concerns approximation of the entire specified coefficient by a strained periodic one, even with an arbitrary size of periodic cell. There are periodic members of the *family* of arrays. The proof gives no obstruction to a different physical model based on a periodic medium sharing the gap, or to local periodic approximations on bounded samples.

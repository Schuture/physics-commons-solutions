**Summary — proved, with an integer certificate in AA.5.** On the regular sequences of Appendix Z, the spatial spin fields at spin one give the vacuum current correlations of three real fermions in each direction. I derive the wave equation as an operator identity, separate the two directions of propagation and determine the normalization of their commutators. The upper estimate on this normalization uses the positivity of a six-current expectation and a finite certificate with 42 entries. The lower estimate uses (Z13). This is a statement about observables accessible on local intervals, sufficient for the entropy lower bound. There is no assumption that those observables exhaust the scaling limit of the chain.

# Appendix AA. The two spin currents on a line

## AA.1. Limiting space from local tests — proved

The chain, spin parameter $m$, speed $v=\pi$, and lengths $l\to\infty$ are as in [BOOST.md](BOOST.md). We prove the current identities first for an arbitrary fixed $m$. Use a regular sequence of lengths and states from Z.5. We can take finite rings with $N/l\to\infty$ approximating those states to arbitrarily small trace error on any prescribed finite windows growing with $l$. In particular take windows of radius $l^2$ and error at most $e^{-l}$, or larger windows and smaller error as needed. We only use local expectations at fixed scaled times in constructing the limiting representation. By (14) and cutting, (Z12) holds on such a sequence of rings. All the tests there have norm $O_f(l)$ and the times are $O(l)$. This choice of rings can be made separately for every term by the definition of a thermodynamic limit point.

Use scaled energy $K_l=l H_+/v$. Write $Q_l^a(f)=\sum_x f(x/l)S_x^a$ on any of the three axes, and $Q_{l,t}^a(f)$ for its time translate by $e^{\mathrm i t K_l}$. Site coordinates here may be integers, with the origin anywhere on the ring. Take smooth compactly supported tests. We will take limits of finite words of the time integrals
\[
                  \int Q_{l,t}^a(f_t)\,dt                         \tag{AA1}
\]
where $f_t(x)$ is smooth and compactly supported in spacetime. Adjoints correspond to complex conjugates. We give the domain and convergence details.

With $P_{\le R}^{l}$ the scaled energy projection up to $R\ge0$, uniformly as $l\to\infty$,
\[
 \|Q_l^a(f)P_{\le R}^l\|\le C_f(1+R),\qquad
 \|(1+K_l)^{1/2}Q_l^a(f)P_{\le R}^l\|\le C_f(1+R)^{3/2}.            \tag{AA2}
\]
For the first bound use (Y6) at $t=l$, with physical energy $E=v(1+R)/l$, adjusting the test by a scalar. For $E$ above its threshold the ordinary $O_f(l)$ bound suffices. For the second use (Y8) multiplied by $l/v$ on a unit vector $\xi$ of the indicated spectral space. The middle term is twice $\|K_l^{1/2}Q_l^a(f)\xi\|^2$, the other two give twice the real part up to sign of $\langle Q_l^a(f)\xi,Q_l^a(f)K_l\xi\rangle$. The first estimate applies also to the latter factor. Use real and imaginary parts for complex tests. Constants can be taken proportional to a fixed finite sum of test derivative norms on any compact support.

In unit energy bins $i,j\ge0$ the norm of the $ij$ block of (AA1) is at most
\[
                     C_{f,r}(1+j)(1+|i-j|)^{-r}                   \tag{AA3}
\]
for every integer $r\ge0$. Take out the scalar phase $e^{\mathrm i(i-j)t}$ and integrate by parts, since the two residual generators in the bins have norm at most one. Thus these operators map vectors uniformly bounded in every norm $\|(1+K_l)^b\,\cdot\,\|$ to such vectors. In fact for each integer $b\ge0$ there is a uniform bound from norm $b+2$ to norm $b$, by summing (AA3) with $r>b+3$. In these bounds and (AA2), one may translate tests by any fixed distance, keeping the same constants.

Pass to a subsequence so that all vacuum word pairings converge, using countable dense tests on increasing compact sets and the bounds just proved. Take the Hilbert space $\mathcal H$ of their formal vectors modulo zero norm and completed, with vacuum $\Omega$. The following details specify the resulting operators and symmetries.

* Time translation of words shifts the times and preserves the pairings. Spatial translation by $y$ sends $f(x)$ to $f(x+y)$, approximated on the lattice by even left shifts with displacement divided by $l$ tending to $y$. The discretization error tends to zero in every test seminorm. We obtain strongly continuous commuting groups, by continuity on the dense words, with generators $K,P$. Also global spin rotations act on the tests in the usual vector representation, fixing the vacuum. The joint spectrum has $K\ge0$ and $|P|\le v K$. For detail, the matrix elements of spacetime translations of a word against itself are limits of the finite spectral Fourier transforms using scaled energies and spatial frequencies $l p$ with $p$ reduced modulo $\pi$ to $[-\pi/2,\pi/2)$. These measures are tight by (AA3) on the words and (Y2) on bounded energy windows. Replacing an even translation by its continuous interpolation costs $o(1)$ there. By uniqueness of the Fourier transform and then density this proves the spectral assertion. The proof uses only a finite cone. The sharp speed for the spin fields comes from (Z12).
* Word vectors belong to $\mathcal D=\bigcap_{b\ge0}\operatorname{Dom} K^b$ and the corresponding weighted inner products converge, by the uniform bounds in higher norms and spectral convergence on each word. Words are dense in $\mathcal D$ for these norms, since convolution with a smooth time kernel of compact support maps Hilbert norm continuously into each such norm and sends words to limits of words in each norm by Riemann sums. Take an approximate identity after Hilbert space approximation. By (AA3) the limiting integrals are well defined on $\mathcal D$, continuous in these norms, and act there by word multiplication. If a formal word vector is zero in norm it is zero in all the weighted norms by interpolation. Thus multiplication is well defined on equivalence classes.
* The sharp-time fields $Q_t^a(f)$ are first defined as maps from $\mathcal D$ into $\mathcal H$. On word vectors take approximate time averages shrinking to $t$. Indeed the difference between times $t,t+h$ on such a vector is $O_f(|h|^{1/2})$, uniformly for bounded times, by (AA2), summation on input energy bins and $|e^{\mathrm i h u}-1|\le 2|hu|^{1/2}$. Uniform weighted bounds apply to the input word and also to its time derivative. Thus the sharp-time fields have the claimed meaning, with convergence also of pairings between **two** such actions on words. The bounds give extension to $\mathcal D$ and (AA2) on bounded-energy inputs in the limit. One can approximate such inputs by time filters of words, using smooth frequency cutoffs equal to one up to $R$ and zero above $R+1$, then narrowing the extra interval. Schwartz time kernels follow from compact kernels by truncation with all derivatives in $L^1$. The same argument transfers form bounds by lower semicontinuity for nonnegative powers of $K$.
* All spacelike commutations used below hold for sufficiently separated supports, specifically at spatial distances exceeding a fixed constant times the time separation, with positive slack. First for (AA1) they hold on $\mathcal D$ by (14), since the number of sites, operator norms and all finite word costs grow at most polynomially and the distance and slack grow proportionally to $l$. Equal-time spin commutation passes as a form on $\mathcal D$ by the previous item. Explicitly, with $Q^a=Q_0^a$,
\[
          [Q^a(f),Q^b(g)]=\mathrm i\sum_c\epsilon_{abc}Q^c(fg).        \tag{AA4}
\]
Here $\epsilon_{abc}$ is the alternating tensor with $\epsilon_{123}=1$.

We will use a further consequence of (Y7). There exist smooth compact real $F_b$ equal to one on any preassigned bounded interval such that, for $\mathcal H_0=\ker K$,
\[
                 \|Q^a(F_b)|_{\mathcal H_0}\|\le C_m/\sqrt b .      \tag{AA5}
\]
Indeed take the average of $b$ dyadic trapezoids as in (Y7) in scaled coordinates with first radius a fixed sufficiently large integer, and smooth by averaging translates with a smooth compact density of small radius. The proof of (Y7) applies termwise with the same estimates since the weights still have $\ell^1$ norm at most four times their radii up to a fixed factor and second difference norm bounded by a constant over the radii. This follows by integrating the slope variation, allowing nonintegral centers or radii. Apply it on the lattice to the energy window $K_l\le r_b$ with fixed $r_b>0$ small enough for the largest radius. Transfer to the kernel by the approximation just described. In addition for $F_b$ equal to one on a sufficiently large neighborhood of any fixed spacetime patch, $Q^a(F_b)$ acts by commutator on local tests (AA1) in that patch exactly as the total spin. Indeed at each time replace the global spin in that commutator by $Q_l^a(F_b)$ using (14) summed over the omitted sites. The sum has an exponentially small bound because the distances increase outside the patch. These facts do not require an invariant vector to be the original vacuum.

## AA.2. From a vector wave equation to two local fields — proved

The linear wave relation on $\Omega$ in (Z12) holds on all of $\mathcal D$. First smear the residual in time, allowing also a common time translation of its three terms, by a smooth compact test. Call the resulting operator $D$. It is an integral of type (AA1) and kills $\Omega$. It kills every word on the vacuum with all factors localized sufficiently far away at bounded times by commutation. To see that it kills every word, pair with an arbitrary word and translate the factors on the right of $D$ independently. In relative translation coordinates this gives a matrix element of
\[
          D U(z_1)Y_1 U(z_2)Y_2\cdots U(z_k)Y_k\Omega,
         \qquad U(t,y)=e^{\mathrm i(tK+yP)} .
\]
Here $Y_i$ are smeared tests. The matrix element vanishes on a nonempty open set by moving all supports to one side. It extends along any one relative coordinate in any direction $(u,w)$ with $u>v|w|$ to a holomorphic function of the step in the upper half-plane continuous to the line. Indeed the generator in that direction is nonnegative. The operators to the left can be moved as adjoint pairings on smooth vectors. In two independent such directions per coordinate use a small open box and uniqueness on a boundary interval successively in all variables, by Schwarz reflection of zero. Thus the pairing vanishes everywhere. By density in the smooth norms this proves the assertion for $D$. Removing the time average gives
\[
             Q_t^a(f)+Q_{-t}^a(f)=2Q^a(C_t f)
                     \quad\text{on }\mathcal D .                    \tag{AA6}
\]

In fact the sharp fields now preserve $\mathcal D$ continuously. Use
\[
 Q^a(f)=Q_t^a(C_t f)+Q_{-t}^a(C_t f)
                          -\tfrac12(Q_{2t}^a(f)+Q_{-2t}^a(f)),
\]
a consequence of (AA6) and $2C_t^2-C_{2t}=1$. Average the right side with a compact smooth density supported at arbitrarily small times. This expresses $Q^a(f)$ by (AA1), and similarly all derivatives in time by shifting the averaging kernels. In particular each field used this way can be realized by time integrals in an arbitrarily small enlargement of its support. All identities initially in forms on $\mathcal D$ become ordinary product identities there. Differentiation of (AA6) gives $\partial_t^2 Q_t^a(f)=Q_t^a(f'')$.

For a compact smooth derivative $f'$ put
\[
 A^a(f')=\tfrac12(Q^a(f')+\partial_t Q_t^a(f)|_0),\qquad
 B^a(f')=\tfrac12(Q^a(f')-\partial_t Q_t^a(f)|_0).
\]
These are continuous operator-valued tests on the subspace of functions of integral zero. They are localized in any interval containing the support of $f'$, since its compact primitive is supported in that interval. Time evolution translates the arguments by $+t,-t$ respectively, by differentiating along the characteristics. They commute across the two families for every pair of spin indices. Indeed at a common time one may move the two arguments far apart, then use equal-time locality. Here and below locality at disjoint equal-time intervals follows by using arbitrarily short smears and (14).

There is a useful observation on uniqueness. A localized operator on $\mathcal D$ expressible both in the $A$ fields and in the $B$ fields, with its time evolution equal to its spatial translates of opposite signs, is invariant under all spatial and time translations. It then commutes with every fixed local test by moving its support away. If a triple of such operators transforms as a spin vector, it is zero. In fact a commutator with $Q^a(F_b)$, with plateau large enough for its original expression, both vanishes by invariance and is the ordinary infinitesimal spin rotation by (AA5) and its commutator assertion. The same argument makes any invariant tensor of two spin indices in this situation a multiple of $\delta_{ab}$. This reasoning also applies to differences of localized expressions and to local words built from both spin axes and time derivatives.

Extend the two families to arbitrary compact smooth $h$. Inside any open interval containing its support write $h=f g$ with $\int f=\int g=0$ and $f,g$ compactly supported in the interval. For example take $f$ equal to one on the support with its integral adjusted by a bump, leaving a second unused subinterval where $f=0$ and where one adjusts $g=h$ by a bump. Define
\[
     A^c(h)=\frac{1}{2\mathrm i}\sum_{a,b}\epsilon_{abc}
                          [A^a(f),A^b(g)]
\]
and analogously $B^c(h)$. Their sum is $Q^c(h)$ by (AA4) and cross commutation. The differences from any other choice, or from the previous definitions when applicable, are opposite across the two families. They satisfy the observation just made and transform as vectors, so vanish. The same argument gives linearity. The choice on each compact set can use fixed $f$ and $g$ linear continuous in $h$, so the extensions are continuous. They propagate as before and commute across the families. For every pair of ordinary tests, the defects from the spin bracket are therefore
\[
 [A^a(f),A^b(g)]-\mathrm i\sum_c\epsilon_{abc}A^c(fg)
      =\delta_{ab}D(f,g),\qquad
 [B^a(f),B^b(g)]-\mathrm i\sum_c\epsilon_{abc}B^c(fg)
      =-\delta_{ab}D(f,g).                                      \tag{AA7}
\]
Indeed they sum to zero and the observation applies to this tensor. Here $D(f,g)$ commutes with all local fields, preserves $\mathcal H_0$ and vanishes for disjoint intervals.

## AA.3. Determining the central form — proved

Write $\Pi_0$ for the projection onto $\mathcal H_0$, a space of spacetime-invariant vectors by the cone. The compression there of each spin-vector test is zero. To see this take matrix elements of its spin commutators with $Q^a(F_b)$ and use (AA5) on both sides. The same argument proves that pairings of products compressed there are rotation invariant. Every vector in this kernel belongs to $\mathcal D$.

We need an upper bound $C_\bullet$ on the spin-averaged oscillator strength. With
\[
         T_j=\tfrac13\sum_a [S_{j+1}^a,[h_{j,j+1},S_{j+1}^a]]
\]
assume a fixed finite set of nonnegative weights $w_i$ of sum one satisfies $\sum_i w_i T_{j+i}\le C_\bullet 1$ on each sufficiently large lattice. This holds with $C_\bullet=J$ of Y.2 and one weight. AA.5 below gives better choices. For any real compact smooth $f$ and unit vector $\xi\in\mathcal H_0$,
\[
           \|K^{1/2}Q^a(f)\xi\|^2
                   \le\frac{C_\bullet}{2v}\int (f')^2 .            \tag{AA8}
\]
Indeed the three left sides are equal by the spin commutator argument, applied first with time translations and then by the spectral theorem. On the lattice average the three double commutators with $K_l$. The operator obtained is
\[
            \frac l v\sum_j (f((j+1)/l)-f(j/l))^2 T_j .
\]
Replacing $T_j$ by the fixed average of its translates costs $o(1)$ in norm by smoothness, so this expression is bounded above by $(C_\bullet/v)\int(f')^2+o(1)$. For rigor in passing to the limit, test on vectors with energy at most $r$, $0<r<1$. The two outside terms of the commutator cost $O_f(r)$ on a unit vector by (AA2). Approximate $\xi$ by word vectors filtered in energy by a smooth function supported below $r$ equal to one at zero, lifting the same filters to the lattice. On the filtered word vectors the pairings of two sharp-time actions, including a relative time translation, converge by AA.1. Lower semicontinuity of the first nonnegative spectral moment gives the bound on the middle term. Approximate $\xi$ at fixed $r$, then let $r$ decrease to zero. This proves (AA8).

For fixed $\xi\in\mathcal H_0$ of norm one and each axis, the vector $A^a(f)\xi$ has a scalar spectral measure of the form $|\hat f(k)|^2 d\nu(k)$ for time translations, supported on $k>0$. More precisely the measure here is the squared norm on each spectral projection of $K$. There is no atom at zero by the vanishing compression. To verify the common measure, convoluting $f$ by a smooth compact $\rho$ multiplies the vector in the spectral representation by $\hat\rho(K)$, by translation covariance. Interchanging $f,\rho$ gives the same vector. On a bounded $k$-interval choose $\rho$ with transform nonzero there and divide the measure of $A^a(\rho)\xi$ by $|\hat\rho|^2$, giving consistency and the assertion. For $B$ the frequency sign is reversed. The two outputs are orthogonal since $P=K$ on the first and $P=-K$ on the second, again by translation of the tests. In particular
\[
       \int_{0}^\infty k|\hat f(k)|^2 d\nu(k)
                  \le\frac{C_\bullet}{2v}\int (f')^2
\]
for real $f$. This implies $d\nu(k)\le C k\,dk$ on $k>0$. For example apply the inequality to real and imaginary parts to get a bound with twice the constant for complex tests. Extend it to Schwartz tests by cutoff and Fatou, then choose arbitrary smooth compact Fourier transforms away from zero.

For real $f,g$ the form $\langle\xi,D(f,g)\xi\rangle$ is now the integral of
$\overline{\hat f}\hat g-\overline{\hat g}\hat f$ against $\nu$ by (AA7). Thus its convolution kernel has Fourier multiplier the odd extension of the density of $\nu$ in the measure $dk/(2\pi)$. The kernel is supported at zero by locality, as seen by taking one test to a delta function with the other fixed away from zero. Hence this multiplier is a polynomial. Indeed a distribution of finite order on a compact neighborhood of a single support point depends only on the finite Taylor jet there, by subtracting the jet and cutting down to the point. Finite order here follows also directly from the linear bound on the Fourier density. By oddness and that bound only a linear term is possible. Polarization gives a bounded positive operator $\kappa$ on $\mathcal H_0$ with
\[
 \begin{split}
   D(f,g)|_{\mathcal H_0}&=\frac{\mathrm i\kappa}{4\pi}\int f' g,\\
   d\nu(k)&=\frac{\langle\xi,\kappa\xi\rangle}{4\pi}\,k\,\frac{dk}{2\pi}
                      \qquad(k>0).                               \tag{AA9}
 \end{split}
\]
For example take one fixed real pair with $\int f'g=1$ to define the bounded form, and use all invariant matrix elements and invariance of the output. The commutator of $B$ has opposite sign, giving the same coefficient at reflected frequency. By (AA8) and (Z12),
\[
           0\le\kappa\le 2 C_\bullet 1,\qquad
                 \langle\Omega,\kappa\Omega\rangle\ge m .          \tag{AA10}
\]
Indeed the energy of $Q^a(f)\xi$ as a quadratic form is $\langle\xi,\kappa\xi\rangle\int(f')^2/(4\pi)$. The unweighted squared norm has $\int |k||\hat f(k)|^2 dk/(2\pi)$ in place of $\int(f')^2$ for real $f$. In using (Z12), sharp-time norms converge by AA.1.

## AA.4. Vacuum moments and positivity — proved

We give an explicit family of comparison representations. We use the following conventions to keep track of the level and all factors of two. On a unit circle with coordinate $y$, take three real fermions with antiperiodic modes $\psi_r^a$, $r\in\mathbb Z+1/2$, satisfying
\[
        (\psi_r^a)^*=\psi_{-r}^a,\qquad
        \{\psi_r^a,\psi_s^b\}=\delta_{ab}\delta_{r,-s}.
\]
Use exterior Fock space on the positive modes, with $\psi_r$ exterior creation for $r>0$. For a cyclic triple $a,b,c$ put
\[
         L_n^a=-\mathrm i\sum_r\psi^b_r\psi^c_{n-r},\qquad
                       L^a(f)=\sum_{n\in\mathbb Z} f_n L_n^a ,
       \quad f_n=\int_0^1 e^{-2\pi\mathrm i n y}f(y)\,dy .
\]
On the finite occupation basis the individual mode sums are finite. The commutator with $\psi_s^b$ is $\mathrm i\sum_c\epsilon_{abc}\psi^c_{n+s}$ by the anticommutators. Hence
\[
 [L_n^a,L_k^b]=\mathrm i\sum_c\epsilon_{abc}L^c_{n+k}
                          -n\,\delta_{ab}\delta_{n,-k}.             \tag{AA11}
\]
Indeed after subtraction of the spin term the commutator commutes with all fermions on the occupation core and is scalar by applying it first to the vacuum. The vacuum value follows since the modes $n\le0$ kill the vacuum, and for $n>0$ the created vector has $n$ orthogonal two-fermion terms of norm one. Thus one triple has $\kappa=2$ in (AA9). Use $q$ independent triples and the sums of their currents to realize $\kappa=2q$, $q=0,1,\ldots$. Use an independent copy with reflected coordinate for $B$.

We record some elementary facts about this calculation. The smears are well defined on finite-particle vectors, including those of unbounded one-particle frequencies, and their products there are continuous in $\|f\|_\infty+(\sum |n||f_n|^2)^{1/2}$. Indeed the number-preserving part is a sum of one-particle multiplication operators with spin matrices projected to positive modes, hence on particle number $d$ has norm at most $C_q d\|f\|_\infty$. The pair creation kernel has squared exterior norm at most $C_q\sum |n||f_n|^2$ by counting positive pairs, and there is the adjoint annihilation for the conjugate test. Exterior multiplication by a two-particle vector on that sector has norm at most $\sqrt{\binom{d+2}{2}}$ times its norm, by the normalized antisymmetrization formula. Thus any smear raises particle count by at most two with a linear norm bound. These bounds justify (AA11) on smooth tests and repeated products by truncation.

Pass to the line by $e^{2\pi\mathrm i y}=(x-\mathrm i)/(x+\mathrm i)$, $0<y<1$, transforming fermion test functions with the real factor $\sqrt{dy/dx}$ and scalar current tests by composition. This preserves positive and negative frequency subspaces of the fermions, since the positive half-integer modes go into linear combinations of $(x+\mathrm i)^{-a}$ with positive integers $a$, and the other modes to their conjugates, as in O.4 of [DUALITY.md](DUALITY.md). The change is unitary and real. The currents are covariant for line translations $f(x)\mapsto f(x+t)$, with nonnegative generator and only the vacuum in its kernel. In detail, use exterior powers of translation on the positive-frequency space, with strictly positive frequencies almost everywhere. The commutator with a fermion test is multiplication by the scalar current test times the spin matrix, by the mode formula above. This determines a transformed current up to a scalar on finite-particle vectors by the same commutation argument. Its vacuum mean zero fixes the scalar. These facts also apply in the reflected copy, with opposite spatial orientation and nonnegative time generator. They verify precisely the translation and energy properties needed below, without an input about a scaling limit.

For each ordered list of $d$ smooth compact line tests with specified spin indices and families $A,B$, the vacuum expectation of their product in this comparison model is a polynomial $P_d(2q)$ of degree at most $\lfloor d/2\rfloor$. Indeed expand the independent sums, assigning equal-copy classes to indices. Each singleton has zero expectation and the number of ways to realize any particular partition is a falling factorial in $q$ for each family. Denote the polynomial in the variable $2q$ by $P_d$. Then **in the lattice limit**, for the same word $Y_1\cdots Y_d$,
\[
              \Pi_0 Y_1\cdots Y_d|_{\mathcal H_0}=P_d(\kappa).      \tag{AA12}
\]
Here and below the constant polynomial for the empty product is one.

For proof proceed by induction. In an adjacent interchange the difference is prescribed by (AA7) on the lattice limit side, moving $D(f,g)$ through all later factors to the invariant vector and using (AA9). On the comparison side the same rule holds by (AA11) on every $2q$ and hence as a polynomial identity. Lower length cases of (AA12) show that the **discrepancy** in (AA12) is symmetric in all the test insertions. Fix invariant vectors for the pairing. Give each test an independent time translate, translating its spatial argument in the prescribed direction. With one time variable free, place that test last by the symmetry of the discrepancy. Its Fourier frequencies in the convention $e^{\mathrm i t k}$ are nonnegative and it has no invariant component, since the compression of a single field vanishes. This follows by moving the other fields as adjoints to the left vector. The polynomial expression has the same property by interpolating it from finitely many comparison models at fixed test length. Place the same test first to get nonpositive frequencies. These are Fourier transforms of finite complex measures by the spectral theorem. Their intersection permits only zero frequency, with no atom there. Thus the discrepancy vanishes. This proves (AA12), with no irreducibility assumption on the limiting representation.

For $r=1,2,3$, positivity implies
\[
                   r!\prod_{j=0}^{r-1}(\kappa-j)\ge0 .              \tag{AA13}
\]
To see this, approximate the circle test $e^{2\pi\mathrm i y}$ in a product of $r$ copies of the raising combination $A^1+\mathrm i A^2$, and use its adjoint product on the left. We must justify the approximation by compact **line** tests. Use smooth real cutoffs equal to zero near the pole and tending to one elsewhere, bounded between zero and one, with homogeneous $H^{1/2}$ seminorm of the removed bump tending to zero. For example take a smooth bump equal to one near zero on the circle and average its dilates of widths $2^{-j-3}$ for $1\le j\le b$. The Fourier coefficients of a bump of width $t$ in this construction (ordinary integer modes on the full unit circle) are bounded by $C t(1+|n|t)^{-3}$ by summation or integration by parts. Two bumps at widths $u\le t$ thus have absolute weighted Fourier pairing bounded by $C u/t$ with weights $|n|$. This gives squared seminorm $O(1/b)$ for the average. Its $L^2$ norm tends to zero too. Multiplication by the single Fourier mode preserves convergence in these two norms. In each comparison model the pair parts converge in norm on each particle sector, and the uniformly bounded multiplication parts converge strongly there by dominated convergence. Hence each fixed product on the vacuum converges by the particle bounds above.

For the limiting circle test, set $F=L^1_1+\mathrm i L^2_1$ in the $q$-triple model, where we use the sum of the currents. Then $[F^*,F]=2q-2 L^3_0$ and $[L^3_0,F]=F$. The vacuum is killed by $F^*$ and $L^3_0$. Commuting one lowering through the powers gives squared norm $r!\prod_{j=0}^{r-1}(2q-j)$ on $F^r\Omega$. The approximating polynomials therefore converge coefficient by coefficient by interpolation at finitely many $2q$. Apply (AA12) to the positive products and take the limit in the bounded polynomial calculus of $\kappa$, proving (AA13).

## AA.5. A finite constraint at spin one — proved and computer-assisted (certified)

By the spin decomposition of T.3, on a bond
\[
               T_j=\frac{(m+1)^2\Pi_0^{\rm bond}-1}{3}.           \tag{AA14}
\]
For clarity, on spin $l$ the sum of the double commutators before division by three has value
$2\sum_{l'}(h_{l'}-h_l)\sum_a\Pi_l S_2^a\Pi_{l'} S_2^a\Pi_l$
in scalar notation. Only $l\pm1$ contribute, with squared coefficients $D_l$ and $(2l+3)D_{l+1}/(2l+1)$ of T.3 at equal spins, taking absent terms zero. Insert $h_l-h_{l-1}=2/l$. The result for $l\ge1$ is
$-((m+1)^2-l^2)/(2l+1)+((m+1)^2-(l+1)^2)/(2l+1)=-1$,
and at zero it is $(m+1)^2-1$.

**Computer-assisted (certified).** At $m=2$ take ten sites and weights on their nine bonds proportional to
\[
                         (10,35,65,90,100,90,65,35,10).
\]
Their weighted average of the singlet projections has norm below $61/100$. Here is the certificate method and its short verification. On alternate sites change basis by spin reversal so each singlet projection is onto $\sum_{a=1}^3|aa\rangle/\sqrt3$ up to an irrelevant vector phase. All entries of the projections are now nonnegative. Use all noncrossing perfect pairings of the ten sites, with each pair assigned that same maximally entangled vector. A singlet projection on neighboring sites already paired fixes the pairing vector. Otherwise it gives $1/3$ times the vector with those sites paired and their two former partners joined. This follows by contracting the two labels, and preserves noncrossing. For the integer weights $w$ displayed above let $T$ be the matrix of these transitions with **input rows**, summed with weights $3w_i$. The entries are integers. There are 42 pairings by the recursion in the script. With $\mathbf 1$ the all-ones vector the integer test is
\[
       z=T^{60}\mathbf 1>0,\qquad 100 Tz<61\cdot 3(\textstyle\sum_i w_i) z
\]
componentwise. Run [tests/link_bound.py](tests/link_bound.py) using standard Python integers, with [output/link_bound.txt](output/link_bound.txt) giving the two minimum margins. The script builds all pairings by the mate of the first site, recursively inside and after that pair. This verifies the strict inequalities without a floating-point eigenvalue comparison.

**Proved reduction to the certificate.** Let $P$ be the weighted average on the full ten-site space. The preceding test bounds the maximum row sum of $(T/(3\sum w_i))^k$ by $C\alpha^k$ for some $\alpha<61/100$, by comparison with $z$. Hence the expectation of $P^k$ on any fixed pairing vector $u$ is at most this bound by the transition rule and unit norms. The full trace is at most $3^{15}\langle u,P^k u\rangle$. Indeed in each product of the projections every matrix entry is either zero or the same positive scalar, since contractions impose only equalities of labels and each free internal component contributes three. The all-first-label diagonal entry realizes that scalar. The trace costs at most $3^{10}$ times it, and the expectation at least $3^{-5}$ times it. Sum the products with their nonnegative coefficients. Take $k$-th roots to obtain the full norm bound, since $P$ is positive. This proof does not require a basis assertion for the pairing vectors.

Thus for spin one we may use $C_\bullet=(9\cdot61/100-1)/3$ in (AA8), with $2C_\bullet<3$. By (AA13) and positivity the spectrum of $\kappa$ is then contained in $\{0,1,2\}$, since the second polynomial excludes $(0,1)$ and the third excludes $(1,2)$. By (AA10) at $m=2$, $\kappa\Omega=2\Omega$. Consequently (AA12) gives the vacuum correlations of **one triple in each direction**. For $m=1$ the same reasoning gives $\kappa\Omega=\Omega$ without the certificate. Indeed the average of two adjacent singlet projections has norm $3/4$, since the two range isometries from one spin space have overlap $1/2$ times a unitary by direct contraction. The norm of their block Gram matrix is $1+1/2$. Thus $2C_\bullet\le4/3<2$ by (AA14) and the second polynomial suffices.

**Numerical.** [tests/boost.py](tests/boost.py) checks (AA14). [tests/triplet.py](tests/triplet.py) checks the time reconstruction, the fermion brackets and the raising norm formula, with output in [output/triplet.txt](output/triplet.txt). Only the separate integer computation above is used as a certificate.


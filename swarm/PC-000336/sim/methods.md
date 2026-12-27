# Numerical methods and independent checks

**Numerical.** These are finite matrix computations in double precision. The algebraic identities below are exact under the specified invertibility and simplicity conditions, with a separate continuum argument in [(D1)–(D14)](../proof/spectral-average.md). The numerical dispersions, eigenvalues, fluxes and Monte Carlo intervals are not certified. The distinct continuum calculations for the same smooth material are in [the gap certificate](../cert/certificate.md), [the occupation test](../cert/single.md) and [Example 3](../proof/examples.md).

## 1. What was measured

Use a cubic torus of side $P$ in conventional cells with
$$
       E(x+P e_i)=e^{2\pi i\theta_i} E(x)
$$
and the same condition on $H$. In this directory **$N$ denotes mesh points per conventional cell per axis**. The site pitch is $A$, and $L=P/A$. We use $\theta=(.25,.25,.25)$ in cycles by default. It is away from the time-reversal invariant twists that make every simple first derivative zero. Use the norm of the vector of derivatives to avoid cancellations. For one simple level the observable is
$$
 v=\frac{|\nabla_\theta f_j|}{2\pi\sqrt3}.
$$
This is an rms over the three phase directions in radians. We measure the following quantities as densities at the test frequency $f$:
$$
 D=P^{-3}\,\mathbb E\sum_j\delta(f-f_j),\quad
 g=\mathbb E\sum_j\delta(f-f_j)v_j,\quad
 g_{\rm typ}=P^3 D\exp\!\left(\frac{\mathbb E\sum_j\delta(f-f_j)\log v_j}{P^3D}\right).
$$
Thus $g$ is mean speed in units of the ensemble level spacing. It is a **local Thouless test**. The statistic is different from the shift between two distant twists, from the phase integral in [G](../proof/weak-cycle.md), and from a measurement of linewidth. The typical version puts a geometric mean on the speeds alone. Both weight by *spectral count*. In particular a median of samples conditioned on having a mode in a bin would have a different meaning. The delta notation means the density given by crossing integrals below. There are no random frequency-bin counts and no Lorentzian broadening parameters. At a degeneracy the full continuum statistic uses (D7). Numerically we sum simple-level formulas, resolving ordered sectors independently. Within a protected crossing of sectors this is the sum for branches with their own good wavevectors. Accidental unresolved degeneracy is a source of numerical error.

Use the translated host and the graded ellipsoid of [Example 3](../proof/examples.md). All coefficients are real and there are no material dynamics or dissipative boundaries. The torus has no external surface. Flux sensitivity tests a mode's response to going around the torus. Shift of the seam is a unitary gauge. No single position of a boundary is selected. A very small velocity could still result from a flat band, an isolated defect in a gap, or cancellation at a particular twist. Hence the density, different twists, dilute limit and common-amplitude tests.

## 2. Full vector grid

[Maxwell code](maxwell.py). Sample the host $\varepsilon_*$ and the ellipsoids on the three edge grids $(m+e_j/2+r)/N$, $m\in\mathbb Z^3$, $r=0$ or $r=(.5,.5,.5)$. Use the adjoint pair of staggered curls $C,C^*$ in cycles per cell. The test equation is
$$
                  C^* C E=f^2\varepsilon E.
$$
For a wavevector $p$ in cycles, with Fourier phases at actual edge and face positions, $C$ has symbol $i q\times$, with
$$
 q_j=\frac{N}{\pi}\sin(\pi p_j/N)
       \left(1+\frac z6+\frac{3 z^2}{40}\right),\qquad z=\sin^2(\pi p_j/N).
$$
The order-eight check adds $5z^3/112$ inside parentheses. These polynomials truncate the series for $\arcsin(t)/t$, giving orders six and eight for well-resolved waves on the grid. The only zeros of all three differences modulo the reciprocal grid occur at zero. Neither these orders nor Richardson extrapolation is assumed to describe the total error for a sampled dielectric. In particular the footprint of a defect changes on a coarse grid.

For one cell at quasi-momentum $k$, $p=m+k$, $-N/2\le m_j<N/2$. Each curl-curl block is $|q|^2 I-q q^T$. The host matrix $S$ is multiplication by $\varepsilon_*$ transformed by the three respective unitary discrete Fourier transforms. It is real in the stated edge phases by inversion, block diagonal in the four parity sectors $(m_1-m_3,m_2-m_3)\bmod 2$ by half-cell translations in two coordinates. For the shifted tests the offsets in the Fourier coefficients include the shift $r$. Twisted torus momenta used to fold these sectors are $k=(l+\theta)/P$, $l\in\{0,\ldots,P-1\}^3$. We invert $C^*C-f^2 S$ retaining **all three components**. In particular even an electric source parallel to $q$ has a response. Taking the discrete divergence in the eigen-equation gives $\operatorname{div}_h(\varepsilon E)=0$ at positive frequency.

Write $B$ for the number of edges of one ellipsoid with $\psi>0$. Let $U$ restrict to all active ellipsoids and multiply on them by $\sqrt{\psi}$. On the whole torus put
$$
       K=f^2 U(C^*C-f^2\varepsilon_*)^{-1}U^* .
$$
For positive active amplitudes $u_i$ the dielectric is $\varepsilon_*+U^*\operatorname{diag}(u_i)U$. Thus at a level $f$ the normalized site vector $a$ obeys
$$
 K a=\operatorname{diag}(\eta_i)a,\quad \eta_i=1/u_i,\qquad
 E=f^2(C^*C-f^2\varepsilon_*)^{-1}U^*a,\qquad a_i=u_i\sqrt\psi E|_i .
$$
These formulas require invertibility of the finite host. The continuum gap alone does not certify that property of the grid. All determinants used here are tested numerically via solves and selected band checks.

One can use a periodic gauge on the integer cell indices. Then the full kernel between possible cells in the torus is a convolution given by inverse FFT of the one-cell blocks. The factors $e^{\pm 2\pi i k\cdot r_{\rm edge}}$ with intra-cell edge coordinates are included before this FFT. The omitted external phases $e^{2\pi i\theta\cdot x_{\rm cell}/P}$ commute with the mark diagonal, and their derivative commutator vanishes between level vectors. For $A>1$ keep only displacements in $A\mathbb Z^3$. Equivalently first sum Bloch blocks over $l$ with the same residue modulo $L$, dividing by $A^3$, then use the $L^3$ inverse FFT. [spaced.py](spaced.py) does this. Permutations preserving $\theta$ reduce the host solves. The ellipsoid has three **different** axes, so the host solves include the union of the required permutations and are remapped before applying the ellipsoid weights. The three derivatives permute as well.

Define $a_f=a^* K_f a$ and $b_l=a^* K_{\theta_l} a$. We differentiate the inverse by $dA^{-1}=-A^{-1}(dA)A^{-1}$. For the $f$ derivative of $f^2 A^{-1}$ the result simplifies to $2f A^{-1}C^* C A^{-1}$. This is positive on level vectors, since $C E=0$ would give $E=0$ at $f>0$. For twists we use $dk/d\theta=I/P$ and include the intra-cell phase derivatives. The implicit derivative of the kernel equation at a simple level gives
$$
        \nabla_\theta f_j=-b/a_f,\qquad
        \partial_{\eta_i} f_j=\|a_i\|^2/a_f.                    \tag{M1}
$$
An additional observable is the inverse participation ratio $\sum_i\|a_i\|^4$ in the **site source vector**. It lies between $1/n$ and one for $n$ active sites. It is neither the inverse participation ratio of the entire electromagnetic energy nor a measurement of the continuum tail length.

## 3. Integrating out one mark

For independent uniform $u_i\in[0,8]$ at active sites, a direct conditional quadrature is possible even if the expected count in a narrow window is tiny. Insert $\sum_i\|a_i\|^2=1$ in each spectral sum. At a fixed active site $i$, condition on everything else, including the other activations. Let $J$ denote all other active indices. The possible inverse marks at this frequency are exactly the eigenvalues above $1/8$ of
$$
             K_{ii}+K_{iJ}(\operatorname{diag}\eta_J-K_{JJ})^{-1}K_{Ji}.
$$
This deletion is invertible almost surely at a fixed regular host frequency in finite dimensions. The determinant is a nonzero polynomial in the random inverse marks, as seen from its highest degree term. The eigenvectors lift with other components $(\operatorname{diag}\eta_J-K_{JJ})^{-1}K_{Ji}a_i$. Normalize the **lift** before evaluating (M1).

At each crossing the $\|a_i\|^2$ cancels the Jacobian denominator by (M1), leaving
$$
       W=\frac{a_f}{8\eta_i^2},\qquad Wv=\frac{\|b\|}{8\eta_i^2\,2\pi\sqrt3}.
$$
For the measure justification see (D10)–(D13). By translation invariance the full estimates of $P^3D,g$ are the empirical means of the sums of $W,Wv$ multiplied by $pL^3$. The tag is always present. In the Bernoulli case the **other** number is drawn as $\operatorname{Binomial}(L^3-1,p)$ with uniform distinct positions, exactly the conditional law. Empty draws retain zero contributions. For the typical value average the paired sums $(\sum W,\sum W\log v)$ over draws before applying the nonlinear formula. All roots of the same draw must be kept together. For the common mark on the full site grid, Bloch decomposition gives $L^3$ matrices of size $B$. One diagonalizes the $K$ block in each, uses the same $W$ without an extra site multiplier since $\sum_i\partial_{\eta_i} f_j=1/a_f$, and sums over sectors. Compare [ensemble.py](ensemble.py), [spaced.py](spaced.py) and [ordered.py](ordered.py).

**Very low density.** To treat $p=10^{-21}$ on the simulated grids, integrate first over configurations with no other active site. The resulting leading coefficients of $D,g$ in $p$ are the single-tag values with the above geometric factors. For $A=1$ the probability of any further activation is at most $(P^3-1)p$. For *every* configuration there are at most $B$ tagged crossings, $1/(8\eta_i^2)\le8$, and the derivative forms in (M1) are bounded by full-grid block operator norms before site restriction. In position gauge these are bounded by the largest one-cell Frobenius norms in the Bloch sum. Thus the $p$-normalized DOS contribution per draw is between zero and $8B F_*$, the $p$-normalized $g$ contribution between zero and $8B P^2 K_* /(2\pi\sqrt3)$, with $F_*$ the maximum $f$ derivative norm and $K_*$ the maximum Euclidean combination of the three $k$ derivative norms. A larger bare block including permuted edges is also valid by compression since $\sqrt\psi\le1$. Multiply the probability bound by the maximum of one and the respective upper bound divided by the isolated value to bound the relative change **from** that value. The probability and norm argument is deterministic. [dilute.csv](../results/dilute.csv) uses numerically evaluated norms, without outward rounding. [isolated.py](isolated.py) uses compensated summation for the one-site block at larger meshes.

## 4. Fast conditional root solver

[eliminate.py](eliminate.py) is used on the fully occupied $A=3$ lattice. The following details specify the approximation and its checks. Diagonalize the on-site kernel identically at every site as $\lambda$. The remainder $E$ is off-site, a torus convolution. At the tag retain every channel. Elsewhere retain the channels with $\eta_i-\lambda_j<t$, starting at $t=.03$, raising it as in the code if needed. For the other channels set $d_{ij}=(\eta_i-\lambda_j)^{-1/2}$, zero on retained channels. Then $Q=d E d$ is a contraction, checked numerically by
$$
 \|Q\|\le \max_k\|\widehat d\, E(k)\widehat d\|,\qquad
 \widehat d_j=\max(t,.125-\lambda_j)^{-1/2}.
$$
Indeed $d$ factors through this constant site-independent diagonal and an extra diagonal contraction, and the remaining convolution diagonalizes by FFT. The maximum with an added $10^{-11}$ is denoted by $q$ in the program.

With $Y=d E_{\cdot,\rm retained}$ add $Y^*(I-Q)^{-1}Y$ to the retained matrix. With all columns resident, $S=\sum_{j=0}^{k-1}Q^jY$ and $T=Q^kY$ give the approximation $Y^* S+S^* T$ through degree $2k-1$, with remainder norm bounded by $\|T\|_F^2/(1-q)$. With split batches we sum the ordinary series over columns, bounding each block remainder by $\|Y\|\|T_{\rm block}\|_F/(1-q)$ with $\|Y\|\le\|E\|/\sqrt t$ and using the larger factor in code. Sum the block bounds. Call the resulting norm estimate $e$. To account for elimination of the other retained channels after that approximation let $H$ be their signed block in the inverse, $C$ its coupling to the tag, and $a$ its smallest singular value. Provided $e<a$, the tag error is at most
$$
        \frac{e(1+\|H^{-1}C\|_F^2)}{1-e/a}.
$$
For instance lift tag vectors to the graph giving zero residual on the other retained channels in the approximate pencil. Congruence by this shear makes it block diagonal. The perturbation on two graph columns costs $e(1+\|H^{-1}C\|^2)$, the new cross term has norm at most $e\sqrt{1+\|H^{-1}C\|^2}$, and eliminating it costs its squared norm divided by $a-e$. With no such channels use $e$ directly. The code tests this bound against one tenth of the distance from the cutoff $.125$ and independently evaluates residuals against the full symbol after lifting. These error estimates address series truncation, not all rounding and conditioning effects.

## 5. Integrating a common shift during a disorder scan

[scan.py](scan.py) uses the same profile and $A=3$ sites with
$$
    \eta_i=c + w X_i+s,\quad u_i=\eta_i^{-1},\quad
    c=.1625,\quad X_i\stackrel{\rm iid}{\sim}\operatorname{Unif}[-1,1],\quad
    s\sim\operatorname{Unif}[-\kappa,\kappa],\quad \kappa=.0015 .
$$
The single independent $s$ applies to the entire sample. This law has **a common offset**, so the kicks are independent conditional on $s$. At $w\le.035$ even the smallest inverse amplitude exceeds $.125$. The center was chosen after inspecting the ordered spectrum, inside the band associated with the higher of the two isolated inverse marks on the coarse mesh. At fixed $s$ the new control parameter is the rms fluctuation $w/\sqrt3$ of the inverse amplitudes. At an ellipsoid center the conditional standard deviation of the increment is
$$
 \left[\frac1{(c+s)^2-w^2}-
        \left(\frac{\log((c+s+w)/(c+s-w))}{2w}\right)^2\right]^{1/2}
$$
by two elementary integrals. The ordered control takes **one** $X$ at all sites, preserving the marginal. Its inverse-mark density at $c+x$ is
$\max(0,\min(2w,2\kappa,w+\kappa-|x|))/(4w\kappa)$ for $w>0$, by convolution. Use it in place of $1/(8\eta^2)$ in the common-mark formula. These paired controls change no length, one-point material statistics, mesh, frequency or twist.

For the random law take **every** eigenpair of
$$
       \mathcal H=K-\operatorname{diag}(c+w X_i)
$$
with eigenvalue in $(-\kappa,\kappa)$. The eigenvalue equals the required $s$. By (M1), $\partial_s f_j=1/a_f$. Each contributes $a_f/(2\kappa)$ to the count density and that weight times $v$ to $g$, with no tag or extra site factor. This estimator does not require following the levels by steps in $s$. Different modes in one sample are generally evaluated at different offsets. It samples the joint distribution of one level and its observables under the given mark law, **not** joint spacings of two levels of a single realization.

### Lifting all modes in an interval

Use the on-site basis as above, here retaining the top two channels at every site. Write
$$
 \mathcal H=\begin{pmatrix}A&B^*\\B&D\end{pmatrix},\quad D=E_{hh}-G,
 \qquad G_{ij,ij}=c+wX_i-\lambda_j,\quad j\ge3 .
$$
Reuse letters within this subsection. The code bounds $\|G^{-1/2} E_{hh} G^{-1/2}\|\le q$ by the same FFT test with a constant diagonal based on $c-.035$. Thus $D\le-\beta I$, $\beta=(1-q)(c-.035-\lambda_3)$, which is checked to exceed $4\kappa$. Iterating $Y\leftarrow G^{-1}(E_{hh}Y-B)$ converges to $Y=D^{-1}B$ in the $G$-weighted norm. Solve the small pencil
$$
       (A-B^*Y)Z=(I+Y^*Y)Z\Lambda,\qquad
       Z^*(I+Y^*Y) Z=I .
$$
Set $W=YZ$. Congruence of $\mathcal H-sI$ on the columns of
$\begin{pmatrix}Z&0\\-W&I\end{pmatrix}$ gives
$$
    \begin{pmatrix}\Lambda-sI&s W^*\\s W&D-sI\end{pmatrix}.
$$
For any $|s|<\beta$ the high block is negative definite. In eliminating it the low eigenvalues move up from $\Lambda-sI$ by between zero and $s^2\|W\|^2/(\beta-|s|)$ by form order. Here $\|W\|^2=\|I-Z^*Z\|$. Thus at two endpoints outside the window with greater distance to $\Lambda$ than this bound, the difference of positive indices **counts** the true eigenvalues between the endpoints by counting the diagonal entries of $\Lambda$ between them. For the inertia identity, the triangular change eliminating the off-diagonal is invertible, and the largest dimension on which the form is positive is invariant under this change. The code searches for such padded endpoints and records the smaller excess in the field $\mathtt{clearance}$.

Let $I_0$ index the predicted low entries inside the padded interval, $J_0$ the rest. In transformed coordinates seek the corresponding subspace with columns $(C,V)^T$ where $C_{I_0}=I$, $C_{J_0}=Q$. The exact equations with matrix of the restriction $S$ give
$$
 \begin{split}
 D V&=(V-W C)S,\qquad
 S=(I-W_{I_0}^*V)^{-1}\Lambda_{I_0},\\
 \Lambda_{J_0}Q-Q\Lambda_{I_0}
    &=Q(S-\Lambda_{I_0})-W_{J_0}^* V S .
 \end{split}
$$
Here subscripts on $W$ denote columns. Starting at zero $Q,V$, iterate the first equation once using $G$, update $S$, then update $Q$ by entrywise division in the last equation. No denominator uses differences between two eigenvalues inside the target subspace. Convergence of this graph iteration is **not** assumed as a theorem. The program stops on failure. It solves the projected pencil on the lifted columns $(Z C,V-W C)^T$, checks orthogonality, tests the residual against the original Fourier kernel, and checks the count and distances to the two inner boundaries and other padded eigenvalues. In exact arithmetic each unit Ritz vector gives a true level within its residual by the spectral theorem. Disjoint residual intervals in the padded region, with their number fixed by inertia, would exclude lost or duplicate roots. Numerical tests use the resolved margins and the Frobenius residual of the block. The comparison with direct diagonalization at $L=2,3$ is in [test_scan.log](../data/test_scan.log). No rounding enclosure is applied to the inertia tests or the derivatives.

## 6. Checks outside the reduction

* [validate.py](validate.py) reconstructs the electric field and compares with an independently implemented local real-space curl with twists only at the seam. For the order-six stencil this uses the forward difference times $1+\Delta/24+3\Delta^2/640$ with $\Delta=2-S-S^*$ along the derivative direction, since its symbol is $4z$. The adjoint uses the backward difference. Test the vector equation and divergence of the displacement, compare derivatives of the inverse with differences at $10^{-6}$ and compare level derivatives with the centered difference of the seam stencil in the energy identity. Also assemble and diagonalize the real-space problem for a small cell. [Output](../data/validate.log) includes the longitudinal norm of $E$ measured with the discrete gradient. [registration.py](registration.py) and its [output](../data/registration.log) repeat selected tests for a common shift by half a mesh spacing.
* [compare_eliminate.py](compare_eliminate.py) and [output](../data/compare.log) compare the accelerated conditional solve with dense direct Schur solves including all derivatives. The raw block residuals reported in the accelerated logs are cumulative maxima through the indicated draw within each program run. In order they give retained rank, series steps, truncation estimate, asymmetry, relative tag asymmetry, amplified estimate divided by cutoff margin, full residual, and discrepancy of the extra derivative contractions where tested. A restart resets these maxima.
* For the scan the stored per-draw diagnostics include the outer count, residual, Gram error, nearest spacing among padded levels, distance to the measurement boundary, and largest imaginary part of the derivative forms. In empty or singleton cases some unused minima take the default value one. The observed checks support the finite-grid computation, with limitations discussed in [the numerical results](../NUMERICS.md).

* [check_inequalities.py](check_inequalities.py) and [output](../data/check_inequalities.log) test the estimates on the approximate Schur eliminations independently. [alias.log](../data/alias.log) compares the coarse site convolution at pitch three with the matrix on the full cubic array followed by subsampling. [test_twists.log](../data/test_twists.log) does this at independent twists, with a dense solve for tagged roots.
* [grid.py](../code/grid.py) and [output](../data/grid.log) are small tests for [the continuum limit](../proof/grid.md). That proof gives convergence for the **arithmetic** phase-averaged observables on a fixed box. Its constants do not give practical mesh error bars.

## 7. Random phases and data reduction

[twists.py](twists.py) repeats the pitch-three test at $N=6$ with independently uniform twist components. For each phase the common-mark sum is evaluated exactly up to numerical eigensolves. The independent-mark estimate is the average of several whole tagged draws with fresh marks at that phase. The numbers of draws per phase are constant within each size. Use [twist_stats.py](twist_stats.py) to resample **phase clusters**, maintaining all grouped disorder draws and the paired common-mark control. A ratio of phase averages uses averages first. The geometric-mean velocity uses the log sum over all clusters divided by their total spectral weight before exponentiation. The columns with prefix common use fully correlated amplitudes. The folded column is the common $g/L^2$, which should agree across sizes in expectation by (GR1). For the individual phase summaries, estimates in the cluster file use only the data at the indicated phase.

[statistics_mx.py](statistics_mx.py) reduces the other tagged draws, the isolated and ordered controls, and the low-density estimates. [scan_stats.py](scan_stats.py) reduces the inverse-amplitude experiments, treating the entire list of roots from one disorder draw as one observation, paired across widths. All three scripts resample 4096 times with replacement, using multinomial counts. Use the 2.5 and 97.5 percentiles of the derived quantities including the fitted slopes. These are sampling diagnostics, with no simultaneous coverage guarantee. The effective number reported for a positive sample contribution $x_j$ is $(\sum x_j)^2/\sum x_j^2$.

For every fitted set of sizes we regress the natural logarithm of the positive response by ordinary least squares on a constant and either side length (exp) or logarithm of side length (power), using all selected sizes equally. For the former the length given for a negative slope is its negative reciprocal. The same calculation on the bootstrap replicates uses independent resampling between sizes. Fits do not include the zero-frequency static kernel or empty windows of the host. They estimate changes on the stated finite sizes. The scripts include several size ranges to show sensitivity to that choice.

## 8. Full reconstruction and spatial observables

**Numerical.** [fields.py](fields.py) uses prefixes of the saved $A=3$ independent-mark runs at fixed twist. At every crossing in the selected draws it repeats the conditional calculation and takes the **full lifted** unit source vector from [eliminate.py](eliminate.py). It checks the roots and all seven recorded columns against the prior sample. The prefixes and mesh sizes are specified by [field_stats.py](field_stats.py) and [reproduce.sh](../reproduce.sh). This is a spatial diagnostic chosen after inspecting the twist data. There is no selection on velocity or shape within those prefixes.

For Bloch label $l$, $k=(l+\theta)/P$, use the unnormalized FFT of the site-vector array at $l\bmod L$ divided by $P^{3/2}$. Multiply by $\sqrt\psi$ and by the intra-cell phase $\exp(-2\pi i k\cdot r_{\rm edge})$. Use the unweighted torus solve for all three components in Section 2 including its $f^2$ factor. This gives electric coefficients for global integer Fourier labels $P m+l$. Magnetic coefficients use $i q\times E/f$ up to an irrelevant constant phase. Before the orthonormal inverse FFT apply the physical edge offsets for $E$, complementary half offsets for $H$ on faces, and the common displacement by minus half a host cell in all three directions. The remaining phase $\exp(2\pi i \theta\cdot n/(NP))$ at fine array index $n$ has modulus one and can be omitted for energy. To compare sources, remove the **inverse** of this phase at the index inside a cell, since the cell-to-cell twist has already been removed from the input source array. The first implementation of that last comparison used the physical offset instead of the fine array index. The independent direct Fourier and real-space check caught this mismatch. [test_fields.log](../data/test_fields.log) is the corrected run. At each root we check the regenerated source and both energy norms. For the code normalization
$$
                \sum\varepsilon|E|^2=\sum |H|^2=f a_f/2
$$
by the equation and Section 2's derivative formula, directly with $K=f^2 U(C^*C-f^2 S)^{-1}U^*$ and the **actual** perturbed permittivity on the left.

We group by integer host cell, using the same conventional assignment for each shifted subgrid, and normalize to unit total electric plus magnetic energy. The stored $b_j$ (column ipr), $R_j^2$ (rms2), and tail beyond separation $P/4$ are computed by circular autocorrelation of this probability array $w$. The shell columns use integer lower edges in Euclidean cell-label distance, inclusive below, exclusive above, and the minimum image. See [(EA1)–(EA3)](../proof/energy.md) for the definition and continuum results. The autocorrelation at offset zero is the cell energy inverse participation ratio. Each first-mode map in [field/](../data/field/) stores the first root of the first nonempty draw, rolled so its hottest cell is at index $\lfloor P/2\rfloor$ on each axis, with a shape of $P$ by $P^2$, last index running fastest. Plots sum along the last axis after reshaping to $P^3$. No smoothing is applied.

The reported RMS is the square root of a ratio of sums, $\sqrt{\sum W R_j^2/\sum W}$ with $W$ in Section 3. Other averages including the cell participation ratio use the same $W$. A velocity-weighted version instead uses $Wv$ and thus emphasizes faster modes. The bounds for Bloch sectors in (EA3) are deterministic for any common amplitude. The resampling unit is a whole tagged draw within its prefix. The prefix sizes are much smaller than the velocity sample and bootstrap intervals do not account for rare shapes absent from the samples. Spatial assignment at the grid scale, finite mesh response and finite side all contribute to the uncertainty.

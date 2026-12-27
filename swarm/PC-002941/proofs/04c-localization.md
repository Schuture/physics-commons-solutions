# 4C. Spectral and dynamical localization on the line

**Proved.** In the small-scattering range of [Section 4](04-leading.md) the one-dimensional example has a stronger property than positivity of the Lyapunov exponent. This section proves it for the actual infinite correlated medium. In particular there are localized modes arbitrarily far down in the nominally transparent slab band.

## C1. Statement

Use fixed physical parameters in (2.1) and the self-adjoint operator $H$ of (3.3) on the whole line in $L^2(w\,dx)$. Equivalently use the form in Section 3.3 on $H^1(\mathbb R)$. The uniform estimate (3.6) on unit cells makes the form closed and bounded below. One construction adds a constant to get a coercive form, solves against square-integrable data in its Hilbert norm, and takes the inverse of this bounded positive injective solution operator, then subtracts the constant. Local integration by parts gives the equation and jumps of Section 3.2. Work in the cell coordinates, so the extra uniform shift is just a unitary translation.

Fix $a,b$ and the compact contrast bound for slabs as in Section 4. Fix $q_0<1$ and $C<\infty$. For sufficiently small $\epsilon_0>0$ take the open set
$$
 \mathcal J=\{ E>0:\ p^2=E-2W>0,\ 2p<q_0,\ 
                    0<|W|<C p^2,\ \epsilon=W^2/p<\epsilon_0\}.
 \tag{C1}
$$
For points this includes any given compact subinterval of $0<E<1/4$ for suitable $q_0$ and every sufficiently small fixed nonzero strength. For slabs, choosing $C$ large enough, it includes an interval $(0,E_0)$ at **any fixed nonzero contrast** $\lambda>-1$. The following hold.

* Almost surely the spectral subspace in $\mathcal J$ is pure point, with eigenvalues dense there. Every eigenfunction in it (at an energy $E\in\mathcal J$) satisfies
$$
 \lim_{|j|\to\infty}\frac{1}{|j|}\log\|(u(j),u'(j))\|=-\gamma(E)<0 .
 \tag{C2}
$$
* For each compact interval $J_0\subset\mathcal J$, let $\psi_l$ be a weighted orthonormal eigenbasis there. With $\chi_j$ the indicator of the $j$th cell, the bound
$$
 \mathbb E\sum_l \|\chi_j\psi_l\|_w\,\|\chi_m\psi_l\|_w
        \le C_1 e^{-c_1 |j-m|^{1/8}}
 \tag{C3}
$$
holds. Thus the expected supremum over time of the norm of propagation between cells after restriction to that interval satisfies the same bound, e.g. for the wave evolution $e^{-it\sqrt H}$ on positive energies. A bounded spectral multiplier of modulus at most one works as well by the rank-one expansion.
* For equal host leads and $E\in J_0$, $\mathbb E\mathcal T_N\le C_1 e^{-c_1 N^{1/8}}$ uniformly. The almost sure log rate at each fixed energy is already in (4.1).

The constants may depend on the fixed interval and the physical parameters. We first prove estimates on $J_0$ using a slightly larger compact interval inside $\mathcal J$. A countable exhaustion suffices. By (4.1)–(4.8), on such intervals $\gamma$ is bounded below by a positive constant and continuous. For continuity use the uniform convergence $\gamma(E+i\eta)\to\gamma(E)$ for $\eta\downarrow0$, which follows from (4.6) and the dyadic argument of (4.8) with arbitrary small $\eta$.

## C2. Locality and a Dirichlet window estimate

For the particular cutoff of Section 1 the majorant for influence on $c$ can be taken to satisfy
$$
                        H(j)\le C_2 e^{-c_2\sqrt{|j|}} .
 \tag{C4}
$$
Here $H(j)$ denotes the kernel of Section 1, not the physical operator. We give the verification. For $|t|<1$ put $d=1-|t|$. On the complex disk of radius $d/4$ about $t$ the real part of $1/(1-z^2)$ is at least $c/d$ by the two fractions $1/(1\pm z)$ with coefficient $1/2$. Thus the $l$th derivative of the bump is bounded by $l!(4/d)^l e^{-c/d}$ times a fixed constant by Cauchy's formula. This is bounded by $C^{l+1}(l!)^2$ by optimizing in $d$ (or use the exponential series). The cutoff has the same type of bound by convolution. On $|t|\le3$ the derivatives of $t^m$ are bounded by $4^m l!$ using a disk of radius one. The product estimate gives $4^m C^{l+1}(l!)^2$ for $\chi(t)t^m$. Integrate by parts $l$ times in the Fourier coefficients with $l$ the integer part of a small multiple of $\sqrt{|j|}$, using $l!\le l^l$. This gives $C4^m e^{-c\sqrt{|j|}}$. The factorial series for $K_0$ in Section 1.2 therefore has a finite $\ell^1$ norm with a small weight $e^{c'\sqrt{|j|}}$, and this norm is less than one for sufficiently small $c'>0$ by (1.5) and continuity. The weight is submultiplicative, so the convolution series gives (C4).

Take **actual** cells on a block $[l,l+N]$ without periodizing the labels. Use Dirichlet boundary conditions. For sufficiently large $N$, at each eigenvalue $E$ in the enlarged compact interval,
$$
         \sum_{j=l}^{l+N-1} \partial_{A_j} E_{\rm eig}
                           \ \ge\ c W^2 .
 \tag{C5}
$$
This statement is uniform over exterior labels. Dirichlet eigenvalues are simple by uniqueness of the equation, and the derivative argument (4.4) works since the endpoint symplectic brackets vanish. We verify the changes from the twisted case.

Let $\xi_j$ be the transformed traveling vector of (4.5) and $S$ its squared norm summed over the $N$ initial cell boundaries. Successive norms in the block are comparable by factors $1+O(\epsilon)$ in either direction by (2.6). Thus
$$
 \max_{l\le j\le l+N}\|\xi_j\|^2\le C(\epsilon+N^{-1}) S,\qquad
 \left|\sum_{j=l}^{l+N-1}\bar\xi_{j,+}\xi_{j,-}\right|
                   \le C(\epsilon+N^{-1}) S/p .
 \tag{C6}
$$
For the first estimate at least a fixed fraction of $\min(N,\epsilon^{-1})$ neighboring terms are comparable to the largest one. The second follows as in (4.5), retaining the two endpoints. In the label derivative of the raw crossing form first increase **all** labels on the line at speed one. The endpoint coordinate changes which no longer telescope cost at most $C|W|(\epsilon+N^{-1})S$ by (2.10). Otherwise the proof of (4.3) applies with (C6). For $N\ge\epsilon^{-1}$ the relative oscillatory error is $O(\epsilon/p)$ and the relative endpoint error is $O(|W|)$. To restrict the simultaneous change to the labels in the block costs at most
$$
 C\,\frac{|W|}{p}\max_j\|\xi_j\|^2
      \sum_{l\le i<l+N}\sum_{j\notin[l,l+N)} H(i-j)
       \le C \frac{|W|}{p}\,\epsilon S .
$$
Indeed the omitted inputs influence only the centers, whose raw transfer derivatives in the scaled coordinates are $O(|W|/p)$ by (2.2). The double sum is bounded by the first absolute moment of the kernel on the two sides. Since $|W|/p=\sqrt{\epsilon/p}=O(\epsilon^{1/3})$, the lower bound in Section 4.1 persists after reducing $\epsilon_0$, proving (C5).

For any small energy interval $B$ in the enlarged compact interval, conditioning on all exterior labels,
$$
       \mathbb P\{\sigma_{\rm D}([l,l+N])\cap B\ne\varnothing
                     \mid \text{exterior}\}\le C N^2 |B|.
 \tag{C7}
$$
Here $\sigma_{\rm D}$ is the Dirichlet spectrum. Use (4.7) without normalization, with (C5) and a smooth majorant of the indicator of $B$ of integral $\le 2|B|$ supported in the transversality range. Each endpoint trace is bounded by $CN|B|$ directly by the finite-interval count of Section 3.3, valid also for Dirichlet ends. The $N$ label integrals give (C7), since the physical parameters are fixed and $W^2$ is bounded below on the compact set. This coarser estimate suffices here.

We also need stability of the finite spectra. If the labels agree in the block and for another $R$ cells on either side, the eigenvalues in a given compact energy range move by at most $C e^{-c\sqrt R}$ for $R$ large, enlarging the range slightly for comparison. Interpolate centers linearly. The maximum displacement has this bound by (C4). Formula (4.4) in physical coordinates and the lower bound in (3.4) give a derivative bounded by a constant times the maximum displacement, independent of $N$, after dividing by the energy form. The simple level therefore continues inside the enlarged range for the entire interpolation.

## C3. Typical growth of the finite Dirichlet determinant

In physical coordinates write $d(P)=P_{12}$ for a product $P$ on a nonempty block and $D_{l,N}(z)=d(P)$ for its Dirichlet characteristic function. Take
$$
           \beta=1/8,\qquad \eta_N=e^{-N^\beta},\qquad
                     t_N=e^{-N^\beta/2}.
$$
Here $t_N$ denotes a window radius only in this section. For each fixed $\delta>0$ we have, except for an event of probability $\le C_\delta e^{-c_\delta N^{1/4}}$, **simultaneously** for all $E\in J_0$,
$$
 \begin{split}
  \log|D_{l,N}(E)|&\le N(\gamma(E)+\delta),\\
  \log|D_{l,N}(E)|&\ge N(\gamma(E)-\delta)
       \quad\text{if }\operatorname{dist}(E,\sigma_{\rm D})>t_N .
 \end{split}
 \tag{C8}
$$

For the proof first use complex $z=E+i\eta$, $0<\eta\le1$. For any nonempty product $P$, the ray of $P e_2$ is in the lower half-plane with $-\operatorname{Im}(\bar u u')\ge c\eta\|(u,u')\|^2$ by the **last** cell in (3.4) and the inverse bound. The kernel ray of the first row $e_1^T P$ lies in the corresponding upper region by backward propagation. Hence their respective distances from the Dirichlet ray are at least $c\eta$, using distance equal to absolute determinant of unit representatives. More generally an output in this lower region has distance at least $c'\eta$ to every closed upper ray, since the normalized flux on complex lines is Lipschitz in this distance (choose phases so the inner product is nonnegative). Thus for nonempty products $A,B$,
$$
 c\eta |d(A)d(B)|\le |d(BA)|\le C\eta^{-2}|d(A)d(B)| .
 \tag{C9}
$$
Indeed pair the first row of $B$ with the second column of $A$. Their individual norms are at least their designated entry moduli and at most $C/\eta$ times those moduli. Also
$$
                |d(P)|\le\|P\|\le C\eta^{-3}|d(P)|.
$$
The first forward cell generates flux of magnitude at least $c\eta$, which only increases. Hence $\|P e_2\|\ge c\sqrt\eta$ and $|d(P)|\ge c\eta^{3/2}$. For the remaining entry use $P_{21}=(P_{11}P_{22}-1)/d(P)$ and the row and column bounds. By concatenating equal-length blocks at fixed $\eta$, (C9) and (3.1) now imply
$$
 \left|N^{-1}\mathbb E\log |D_{l,N}(E+i\eta)|-\gamma(E+i\eta)\right|
                  \le C\log(C/\eta)/N .
 \tag{C10}
$$
Independence of blocks is unnecessary.

If just one physical cell matrix changes, the change of $\log|D_{l,N}(z)|$ is bounded by
$$
             C\min\{\log(C/\eta),\,\|\Delta M\|/\eta\}.
$$
In fact pair the incident column from the left with the outgoing row from the right, inserting that cell between them. The modulus of the pairing is between $c\eta$ and $C$ times the product of the two norms, by the flux separation after the inserted cell. This includes empty tails, using the closed half-planes. Use the log ratio and also the difference estimate divided by the smaller modulus. Cells can be changed successively since the bounds hold for arbitrary compositions of allowed cells.
At $\eta=\eta_N$ the variation from changing input label $j$ is therefore at most
$$
 L_j=C\sum_{i=l}^{l+N-1}\min\{N^\beta,e^{N^\beta-c\sqrt{|j-i|}}\}.
$$
Use (C4), also allowing the direct effect on the cell's own separation. The kernel inside the sum has $\ell^1$ norm $\le C N^{3\beta}$ by splitting at $|j-i|=C' N^{2\beta}$ with $C'$ large. By the triangle inequality for translates of the block indicator in $\ell^2$,
$$
                   \sum_j L_j^2\le C N^{1+6\beta}.
$$
Consequently the probability of deviation of the log modulus from its expectation by $\delta N/4$ is at most $2\exp(-c_\delta N^{1-6\beta})$. For clarity, reveal labels successively. Each conditional difference of the expectation has absolute value at most $L_j$ by independence, and has conditional exponential moment at most $\cosh(sL_j)\le e^{s^2 L_j^2/2}$ by convexity and centering. Multiply the bounds and optimize exponential Markov in $s$ on each side. The passage through infinitely many labels follows from uniform approximation for fixed $N,\eta$ or bounded convergence of the conditional expectations.

The energy derivative of $\log|D_{l,N}(E+i\eta)|$ has absolute value at most $CN/\eta$, by the same one-step argument and bounded energy derivatives. Use an energy net of mesh $\eta_N^2$ in $J_0$ and sum the exceptional probabilities, using $1-6\beta=1/4>\beta$. Together with (C10), uniform continuity of $\gamma$ and the uniform upper half-plane limit, this gives the two estimates of (C8) for the *damped* log determinant (even without the distance restriction), allowing half the indicated error.

For the last step we have, with $E_j$ now the block's Dirichlet eigenvalues,
$$
 \log|D_{l,N}(E+i\eta)|-\log|D_{l,N}(E)|
        =\frac12\sum_j\log\left(1+\frac{\eta^2}{(E_j-E)^2}\right).
 \tag{C11}
$$
Indeed the log derivative again equals the negative trace of the resolvent. In Section 3.3's transfer computation replace $(P-i\mathbf1)^{-1}$ by $e_2 e_1^T/d(P)$ for the two Dirichlet ends, since the initial vector is along $e_2$ and the first final entry must vanish. This gives the identical trace proof. Integrate in $\eta$, with the infinite value allowed on a zero. Nonnegativity gives the upper inequality in (C8). Under the distance condition use the finite-interval count to bound (C11) by $C N\eta_N^2/t_N^2$ at $\eta_N$, proving the lower one. As one consequence, at each fixed energy use (C7) to discard the exceptional distance event. Equations (3.2) and (C8) then give the asserted bound on mean transmitted power. Cutting through partial cells changes the transfer norm by bounded factors at fixed parameters.

## C4. Two separated blocks

Take two blocks of lengths comparable to $R$, separated by at least $cR$ for some fixed $c>0$. Except for probability at most $C e^{-c' R^\beta}$ no $E\in J_0$ is within $t_N$ of the spectra of **both** Dirichlet blocks, using each block's own $N$. In fact freeze exterior labels outside separate disjoint extensions of the two blocks by $\lfloor cR/4\rfloor$ at each end. Recompute the centers by the full infinite equation with those frozen exterior values. The two truncated spectra are independent. The movement bound after (C7) is much smaller than either window. Condition on the first truncated spectrum, with $O(R)$ levels in the enlarged compact interval. Apply (C7) to the second one at these levels with radius $2(t_{N_1}+t_{N_2})$. The factor $O(R^3)$ is absorbed by decreasing $c'$.

On a block $[l,r]$ where $\operatorname{dist}(E,\sigma_{\rm D})>t_{r-l}$, any solution satisfies for an interior integer $j$
$$
 u(j)=\frac{D_{j,r-j}(E)}{D_{l,r-l}(E)}u(l)
                 +\frac{D_{l,j-l}(E)}{D_{l,r-l}(E)}u(r)
 \tag{C12}
$$
by determinant one. Use (C8) on the full block and on the two subblocks. At the middle cell of an even block $[j-L,j+L]$, applying the same estimates for $j$ and $j+1$ gives
$$
 \|\chi_j u\|_w+\|(u(j),u'(j))\|
       \le C \exp\{-\gamma(E)L+4\delta L\}
                    (|u(j-L)|+|u(j+L)|).
 \tag{C13}
$$
Here the factor for the shift by one is bounded uniformly. Bounds of $u(j),u(j+1)$ control data through the cell since the physical $12$ entry is bounded away from zero by (2.2), or continuity of the physical transfer near the free one with $2p\le1$, and $\epsilon_0$ small. The result holds for at least one of the two separated blocks simultaneously at **each** $E\in J_0$, off a single event of probability $\le C_\delta e^{-c_\delta R^\beta}$. Use the union of the double-resonance exception and the finitely many (C8) exceptions. Which block works may depend on $E$.

For any rational $0<\alpha<1/4$ and integer $m$ with $R=|m|$ large, take the first center $0$ with half-length $\lfloor\alpha R\rfloor$ and the other center $m$ with half-length $\lfloor(1-3\alpha)R\rfloor$. The above probabilities are summable. Almost surely for all sufficiently large $|m|$ the alternative holds, simultaneously for every $E$ and every solution, for each fixed such $\alpha$ and each fixed positive rational $\delta$ on one common event of probability one. Given a nonzero solution with polynomially bounded data at integers, the origin block cannot satisfy (C13) for all large $|m|$ with $4\delta<\inf_{J_0}\gamma$, since its left side is strictly positive and fixed. In fact it fails for every sufficiently large $|m|$. Thus at $m$ we get upper rate at most $-(1-3\alpha)(\gamma(E)-4\delta)$, and then at most $-\gamma(E)$.

For the other direction the real log transfer norms from the origin have upper rate at most $\gamma(E)$ simultaneously for all $E\in J_0$ almost surely. For a fixed block size divide the product into such blocks and a bounded remainder. The average of the block log norms converges to its expectation uniformly in $E$ by uniform continuity for fixed size, finite energy nets, and the continuous-observable law of Section 3.1 with the shift by that block size. Do this also to the left and take the infimum over block sizes by (3.1), using equality of inverse and direct norms for determinant one. No solution with nonzero initial vector can decay faster. This proves (C2) for all polynomially bounded solutions.

## C5. Producing the eigenfunctions and dynamical bound

We give the spectral argument to avoid assuming that every energy has an appropriately bounded solution. Fix $g$ in the weighted space and its finite spectral measure $\nu_g$ on $J_0$. Let $f\mapsto u_f=f(H)g$ with $f$ extended by zero off $J_0$. This map is isometric from $L^2(\nu_g)$, with uniformly bounded operator graph norm per unit input. The form bound and the interval trace estimates as in Section 4.1 imply that evaluation of $u_f$ at each point and of $u_f'$ at integer boundaries are bounded functionals of $f$, uniformly in position. Hence there are vector densities $v_j(E)$ in $L^2(\nu_g)$ representing the boundary data at each $j$, with norms uniformly bounded. Use the convention that the functional is $\int v_j(E) f(E)d\nu_g(E)$. Include scalar value densities also at a countable dense set of interior points per cell.

These data solve the transfer equation for $\nu_g$-almost every $E$. To verify, partition $J_0$ in $O(1/h)$ intervals of length at most $h$. For $f$ supported on one interval about $E_*$ the physical equation for $u_f$ has source $w u_{(E-E_*) f}$ relative to its homogeneous part at $E_*$. The norm of this source on a cell is $\le C h\|f\|_{L^2(\nu_g)}$. Variation of constants gives the corresponding boundary data relation with transfer $M_j(E_*)$ and error at most $C h\|f\|$, with the same estimate for a value inside a cell. Thus the $L^2(\nu_g)$ norm of the density error on that interval is at most $C h$. Summing squares over intervals and replacing $M_j(E_*)$ by $M_j(E)$ by uniform continuity proves the equation in the limit, also at the countably many values. In particular these are the data of a nonzero solution for almost every $E$ for this measure. Otherwise on a positive-measure set all values of the solution vanish, and using its indicator as $f$ gives a continuous $u_f$ vanishing on a dense set, contradicting isometry.

By summing $(1+|j|)^{-2}\|v_j(E)\|^2$ in the measure, the data are polynomially bounded almost everywhere. Section C4 therefore makes these solutions exponentially decaying at both ends. They belong to the operator domain by the cell equation, integrable squared field and derivative, and the matching conditions (test the form first on compact support). Thus $\nu_g$ is carried by eigenvalues. Applying this to a countable dense set of $g$ gives pure point spectrum there, since there are only countably many distinct eigenvalues in a separable space. Every actual eigenfunction has bounded integer data by (3.4) and hence satisfies (C2).

To verify that the interval is populated, the constant-label medium has a strict passband throughout $\mathcal J$. In fact (2.6) gives trace $2\cos p+O(\epsilon)$ by constant conjugacy there, with $\epsilon/p^2\to0$ uniformly as $\epsilon_0\to0$ by $p\gtrsim\epsilon^{1/3}$. At each fixed such $E$ a Bloch solution has bounded data with norms bounded away from zero. Almost surely there are segments of arbitrarily large prescribed lengths approximating the constant-label medium to any prescribed accuracy, by continuity of the centers and occurrences of finite cylinder events of positive probability in disjoint input blocks. Use countably many lengths and tolerances. On each length $L$ choose the tolerance so the solution of the **actual** equation from the same initial data approximates those data uniformly at all $L$ boundaries, by finite-product continuity. Multiply this solution by a smooth cutoff supported in the segment and one on its middle third, with first and second derivatives $O(L^{-1})$ and $O(L^{-2})$. Jumps still satisfy the required conditions, and the normalized residual under $H-E$ is $O(L^{-1})$ by (3.4) and the bounded within-cell transfers. A bounded inverse would contradict this. Applying the argument on a countable dense set gives the whole open set in the spectrum by closedness, hence density of eigenvalues there by pure point spectral projections.

Finally for $R=|j-m|$ take equal half-lengths $\lfloor R/4\rfloor$ in (C13), centered at $j,m$, and fix $4\delta<\inf_{J_0}\gamma$. Split the eigenfunctions according to which cell has the small bound. At any integer $l$,
$$
 \sum_{E_s\in J_0} (|\psi_s(l)|^2+|\psi_s'(l)|^2)\le C,
       \qquad
 \sum_{E_s\in J_0}\|\chi_l\psi_s\|_w^2\le C .
$$
Use boundedness of the trace functionals on the spectral subspace and (3.4). Cauchy–Schwarz applied to the endpoint values times the other local norm gives a bound $C e^{-cR}$ for the sum in (C3) on the good event. On the exceptional event use the same trace bounds without (C13) to get a constant. This proves (C3), enlarging constants for small $R$.

**Numerical.** [The localization checks](../data/check_loc.txt) test the weighted influence bound, finite Dirichlet derivatives with only interior labels moved, exterior sensitivity, complex determinant comparisons, the concentration scales and the real propagation formula. The proof of localization uses the analytic estimates, independently of observed localization lengths.
